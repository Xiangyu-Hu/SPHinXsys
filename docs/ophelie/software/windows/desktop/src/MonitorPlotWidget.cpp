#include "MonitorPlotWidget.h"

#include <QFile>
#include <QPainter>
#include <QPainterPath>
#include <QSizePolicy>
#include <QTextStream>
#include <QtMath>

#include <limits>

MonitorPlotWidget::MonitorPlotWidget(QWidget *parent) : QWidget(parent) {
    setMinimumHeight(180);
    setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
}

void MonitorPlotWidget::clearLiveSeries() {
    liveX_.clear();
    liveY_.clear();
    preferLive_ = false;
    update();
}

void MonitorPlotWidget::appendLiveSample(double physTimeS, double yValue, const QString &yLabel) {
    if (!qIsFinite(physTimeS) || !qIsFinite(yValue))
        return;
    if (!liveX_.isEmpty() && qAbs(liveX_.last() - physTimeS) < 1.0e-12)
        return;
    liveX_.push_back(physTimeS);
    liveY_.push_back(yValue);
    if (!yLabel.isEmpty())
        liveYLabel_ = yLabel;
    preferLive_ = true;
    // Cap memory for long runs.
    if (liveX_.size() > 5000) {
        liveX_.remove(0, liveX_.size() - 4000);
        liveY_.remove(0, liveY_.size() - 4000);
    }
    update();
}

QStringList MonitorPlotWidget::columnNames() const {
    if (preferLive_ && !liveX_.isEmpty())
        return {QStringLiteral("physical_time_s"), liveYLabel_};
    return headers_;
}

int MonitorPlotWidget::rowCount() const {
    if (preferLive_ && !liveX_.isEmpty())
        return liveX_.size();
    return static_cast<int>(columns_.isEmpty() ? 0 : columns_.first().size());
}

QVector<double> MonitorPlotWidget::activeX() const {
    if (preferLive_ && !liveX_.isEmpty())
        return liveX_;
    if (xCol_ >= 0 && xCol_ < columns_.size())
        return columns_[xCol_];
    return {};
}

QVector<double> MonitorPlotWidget::activeY() const {
    if (preferLive_ && !liveY_.isEmpty())
        return liveY_;
    if (yCol_ >= 0 && yCol_ < columns_.size())
        return columns_[yCol_];
    return {};
}

QString MonitorPlotWidget::activeXLabel() const {
    if (preferLive_ && !liveX_.isEmpty())
        return QStringLiteral("physical_time_s");
    return headers_.value(xCol_);
}

QString MonitorPlotWidget::activeYLabel() const {
    if (preferLive_ && !liveY_.isEmpty())
        return liveYLabel_;
    return headers_.value(yCol_);
}

bool MonitorPlotWidget::loadCsv(const QString &path) {
    path_.clear();
    headers_.clear();
    columns_.clear();
    xCol_ = 0;
    yCol_ = 1;
    if (path.isEmpty()) {
        // Keep live series if any (abort / mid-run).
        update();
        return hasLiveSeries();
    }

    QFile f(path);
    if (!f.open(QIODevice::ReadOnly | QIODevice::Text)) {
        update();
        return hasLiveSeries();
    }

    QTextStream in(&f);
    const QString headerLine = in.readLine().trimmed();
    if (headerLine.isEmpty()) {
        update();
        return hasLiveSeries();
    }
    headers_ = headerLine.split(',', Qt::KeepEmptyParts);
    for (auto &h : headers_)
        h = h.trimmed();
    if (headers_.isEmpty()) {
        update();
        return hasLiveSeries();
    }

    columns_.resize(headers_.size());
    while (!in.atEnd()) {
        const QString line = in.readLine().trimmed();
        if (line.isEmpty())
            continue;
        const QStringList parts = line.split(',', Qt::KeepEmptyParts);
        for (int c = 0; c < headers_.size(); ++c) {
            bool ok = false;
            const double v = (c < parts.size()) ? parts[c].trimmed().toDouble(&ok) : 0.0;
            columns_[c].push_back(ok ? v : std::numeric_limits<double>::quiet_NaN());
        }
    }
    path_ = path;

    auto findCol = [this](const QStringList &names) {
        for (const auto &n : names) {
            const int i = headers_.indexOf(n);
            if (i >= 0)
                return i;
        }
        return -1;
    };
    const int tCol = findCol({"physical_time_s", "time_s", "t"});
    const int stepCol = findCol({"advection_step", "step", "N"});
    xCol_ = tCol >= 0 ? tCol : (stepCol >= 0 ? stepCol : 0);

    const int yPrefer = findCol({"energy_residual_rel", "energy_residual", "torque_z_Nm", "u_max_mps", "U_max",
                                 "elastic_offset_m", "dE_dt"});
    yCol_ = yPrefer >= 0 ? yPrefer : qMin(1, headers_.size() - 1);

    const int csvRows = rowCount(); // uses columns_ when preferLive_ still true — fix below
    const int csvN = columns_.isEmpty() ? 0 : columns_.first().size();
    // Prefer CSV only when it has at least as many points as live (finished run).
    if (csvN >= liveX_.size() && csvN >= 1)
        preferLive_ = false;
    else if (!liveX_.isEmpty())
        preferLive_ = true;

    Q_UNUSED(csvRows);
    update();
    return csvN > 0 || hasLiveSeries() || !headers_.isEmpty();
}

void MonitorPlotWidget::setAxes(int xCol, int yCol) {
    if (preferLive_ && !liveX_.isEmpty())
        return; // live series is fixed t vs U_max
    if (xCol < 0 || xCol >= headers_.size() || yCol < 0 || yCol >= headers_.size())
        return;
    xCol_ = xCol;
    yCol_ = yCol;
    update();
}

QStringList MonitorPlotWidget::recentRowsText(int maxRows) const {
    QStringList out;
    const auto xs = activeX();
    const auto ys = activeY();
    if (xs.isEmpty() || ys.isEmpty())
        return out;
    out << (activeXLabel() + " | " + activeYLabel());
    const int n = qMin(xs.size(), ys.size());
    const int start = qMax(0, n - maxRows);
    for (int r = start; r < n; ++r)
        out << QString("%1 | %2").arg(xs[r], 0, 'g', 5).arg(ys[r], 0, 'g', 5);
    if (preferLive_)
        out << QString::fromUtf8("（实时日志采样，断算也会保留）");
    return out;
}

void MonitorPlotWidget::paintEvent(QPaintEvent *) {
    QPainter p(this);
    p.fillRect(rect(), QColor(27, 34, 40));
    p.setRenderHint(QPainter::Antialiasing, true);

    const QRect plot = rect().adjusted(48, 16, -16, -36);
    p.setPen(QPen(QColor(60, 70, 80), 1));
    p.drawRect(plot);

    const auto xs = activeX();
    const auto ys = activeY();
    if (xs.isEmpty() || ys.isEmpty()) {
        p.setPen(QColor(180, 190, 200));
        p.drawText(plot, Qt::AlignCenter,
                   QString::fromUtf8("暂无监控曲线数据\n运行中会按日志实时追加；断算也会保留已采到的点"));
        return;
    }

    double xmin = std::numeric_limits<double>::infinity();
    double xmax = -std::numeric_limits<double>::infinity();
    double ymin = std::numeric_limits<double>::infinity();
    double ymax = -std::numeric_limits<double>::infinity();
    int valid = 0;
    for (int i = 0; i < xs.size() && i < ys.size(); ++i) {
        if (!qIsFinite(xs[i]) || !qIsFinite(ys[i]))
            continue;
        xmin = qMin(xmin, xs[i]);
        xmax = qMax(xmax, xs[i]);
        ymin = qMin(ymin, ys[i]);
        ymax = qMax(ymax, ys[i]);
        ++valid;
    }
    if (valid < 1) {
        p.setPen(QColor(180, 190, 200));
        p.drawText(plot, Qt::AlignCenter, QString::fromUtf8("数值无效"));
        return;
    }
    if (qFuzzyCompare(xmin, xmax)) {
        xmin -= 1.0;
        xmax += 1.0;
    }
    if (qFuzzyCompare(ymin, ymax)) {
        ymin -= qMax(1.0e-6, qAbs(ymin) * 0.05 + 0.01);
        ymax += qMax(1.0e-6, qAbs(ymax) * 0.05 + 0.01);
    }
    const double dx = 0.02 * (xmax - xmin);
    const double dy = 0.08 * (ymax - ymin);
    xmin -= dx;
    xmax += dx;
    ymin -= dy;
    ymax += dy;

    auto mapX = [&](double x) {
        return plot.left() + (x - xmin) / (xmax - xmin) * plot.width();
    };
    auto mapY = [&](double y) {
        return plot.bottom() - (y - ymin) / (ymax - ymin) * plot.height();
    };

    QPainterPath path;
    bool started = false;
    QPointF lastPt;
    for (int i = 0; i < xs.size() && i < ys.size(); ++i) {
        if (!qIsFinite(xs[i]) || !qIsFinite(ys[i]))
            continue;
        const QPointF pt(mapX(xs[i]), mapY(ys[i]));
        lastPt = pt;
        if (!started) {
            path.moveTo(pt);
            started = true;
        } else {
            path.lineTo(pt);
        }
        // Always draw markers so a single abort sample is visible.
        p.setPen(Qt::NoPen);
        p.setBrush(lineColor_);
        p.drawEllipse(pt, 3.0, 3.0);
    }
    if (valid >= 2) {
        p.setBrush(Qt::NoBrush);
        p.setPen(QPen(lineColor_, 2.0));
        p.drawPath(path);
    }

    p.setPen(QColor(200, 210, 220));
    p.drawText(QRect(plot.left(), height() - 28, plot.width(), 24), Qt::AlignHCenter | Qt::AlignVCenter,
               activeXLabel());
    p.save();
    p.translate(14, plot.center().y());
    p.rotate(-90);
    p.drawText(QRect(-plot.height() / 2, -12, plot.height(), 24), Qt::AlignCenter, activeYLabel());
    p.restore();

    p.setPen(QColor(140, 150, 160));
    const QString src = preferLive_ ? QString::fromUtf8("实时") : QString::fromUtf8("CSV");
    p.drawText(plot.adjusted(6, 4, -6, -4), Qt::AlignTop | Qt::AlignLeft,
               QString("%1 pts · %2").arg(valid).arg(src));
}
