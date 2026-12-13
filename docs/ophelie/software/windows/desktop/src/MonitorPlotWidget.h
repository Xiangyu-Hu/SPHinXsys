#pragma once

#include <QColor>
#include <QString>
#include <QStringList>
#include <QVector>
#include <QWidget>

/** Lightweight 2D line plot for solver monitor CSV / live log samples (no Qt Charts). */
class MonitorPlotWidget : public QWidget {
    Q_OBJECT
public:
    explicit MonitorPlotWidget(QWidget *parent = nullptr);

    bool loadCsv(const QString &path);
    /** Clear live series; call when a new solve starts. */
    void clearLiveSeries();
    /** Append one live sample from solver stdout (works while CSV is locked / on abort). */
    void appendLiveSample(double physTimeS, double yValue, const QString &yLabel = QStringLiteral("U_max"));
    bool hasLiveSeries() const { return !liveX_.isEmpty(); }
    int liveSampleCount() const { return liveX_.size(); }

    QStringList columnNames() const;
    int rowCount() const;
    void setAxes(int xCol, int yCol);
    int xColumn() const { return xCol_; }
    int yColumn() const { return yCol_; }
    QString sourcePath() const { return path_; }
    QStringList recentRowsText(int maxRows = 12) const;

protected:
    void paintEvent(QPaintEvent *event) override;

private:
    QVector<double> activeX() const;
    QVector<double> activeY() const;
    QString activeXLabel() const;
    QString activeYLabel() const;

    QString path_;
    QStringList headers_;
    QVector<QVector<double>> columns_;
    int xCol_ = 0;
    int yCol_ = 1;
    QColor lineColor_{31, 157, 143};

    // Live series from log (preferred while running / after abort if CSV empty).
    QVector<double> liveX_;
    QVector<double> liveY_;
    QString liveYLabel_{QStringLiteral("U_max")};
    bool preferLive_ = false;
};
