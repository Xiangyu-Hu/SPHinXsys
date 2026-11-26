#include "MonitorPlotWidget.h"

#include <QPainter>
#include <QPaintEvent>
#include <QSizePolicy>
#include <QtMath>
#include <algorithm>

MonitorPlotWidget::MonitorPlotWidget(QWidget *parent) : QWidget(parent) {
  setMinimumHeight(160);
  setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
  setAutoFillBackground(true);
  QPalette pal = palette();
  pal.setColor(QPalette::Window, QColor(24, 24, 24));
  setPalette(pal);
}

void MonitorPlotWidget::clear() {
  data_.clear();
  series_order_.clear();
  active_.clear();
  update();
}

void MonitorPlotWidget::setSeriesNames(const QStringList &names) {
  for (const auto &n : names) {
    if (!series_order_.contains(n)) series_order_ << n;
    if (!data_.contains(n)) data_.insert(n, {});
  }
  if (active_.isEmpty() && !series_order_.isEmpty()) active_ = series_order_.first();
  update();
}

void MonitorPlotWidget::appendPoint(const QString &series, double physical_time_s, double value) {
  if (series.isEmpty()) return;
  if (!data_.contains(series)) {
    data_.insert(series, {});
    series_order_ << series;
  }
  data_[series].append(QPointF(physical_time_s, value));
  if (active_.isEmpty()) active_ = series;
  update();
}

void MonitorPlotWidget::setActiveSeries(const QString &name) {
  if (active_ == name) return;
  active_ = name;
  emit activeSeriesChanged(name);
  update();
}

void MonitorPlotWidget::paintEvent(QPaintEvent *) {
  QPainter p(this);
  p.fillRect(rect(), QColor(24, 24, 24));
  const QRect plot = rect().adjusted(48, 16, -16, -36);
  p.setPen(QColor(70, 70, 70));
  p.drawRect(plot);

  if (active_.isEmpty() || !data_.contains(active_) || data_[active_].isEmpty()) {
    p.setPen(QColor(160, 160, 160));
    p.drawText(plot, Qt::AlignCenter, QStringLiteral("监控曲线（选择序列；横轴=物理时间 t）"));
    return;
  }

  const auto &pts = data_[active_];
  double xmin = pts.first().x(), xmax = pts.first().x();
  double ymin = pts.first().y(), ymax = pts.first().y();
  for (const auto &pt : pts) {
    xmin = std::min(xmin, pt.x());
    xmax = std::max(xmax, pt.x());
    ymin = std::min(ymin, pt.y());
    ymax = std::max(ymax, pt.y());
  }
  if (qFuzzyCompare(xmin, xmax)) {
    xmin -= 1.0;
    xmax += 1.0;
  }
  if (qFuzzyCompare(ymin, ymax)) {
    ymin -= 1.0;
    ymax += 1.0;
  }
  const double ypad = 0.05 * (ymax - ymin);
  ymin -= ypad;
  ymax += ypad;

  auto map = [&](const QPointF &pt) -> QPointF {
    const double u = (pt.x() - xmin) / (xmax - xmin);
    const double v = (pt.y() - ymin) / (ymax - ymin);
    return QPointF(plot.left() + u * plot.width(), plot.bottom() - v * plot.height());
  };

  p.setPen(QPen(QColor(80, 180, 255), 2.0));
  for (int i = 1; i < pts.size(); ++i) p.drawLine(map(pts[i - 1]), map(pts[i]));
  p.setPen(QColor(200, 200, 200));
  p.drawText(QRect(plot.left(), height() - 28, plot.width(), 24), Qt::AlignCenter,
             QStringLiteral("t [s]  %1 → %2").arg(xmin, 0, 'g', 4).arg(xmax, 0, 'g', 4));
  p.save();
  p.translate(14, plot.center().y());
  p.rotate(-90);
  p.drawText(QRect(-plot.height() / 2, -12, plot.height(), 24), Qt::AlignCenter, active_);
  p.restore();
  p.setPen(QColor(140, 140, 140));
  p.drawText(QPoint(plot.left(), plot.top() - 2), QStringLiteral("%1").arg(ymax, 0, 'g', 4));
  p.drawText(QPoint(plot.left(), plot.bottom() + 12), QStringLiteral("%1").arg(ymin, 0, 'g', 4));
}
