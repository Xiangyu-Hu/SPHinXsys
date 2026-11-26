#pragma once

#include <QColor>
#include <QMap>
#include <QString>
#include <QStringList>
#include <QVector>
#include <QWidget>
#include <QPointF>

/** Simple single-series monitor plot: X = physical time, one curve at a time. */
class MonitorPlotWidget : public QWidget {
  Q_OBJECT
public:
  explicit MonitorPlotWidget(QWidget *parent = nullptr);

  void clear();
  void setSeriesNames(const QStringList &names);
  void appendPoint(const QString &series, double physical_time_s, double value);
  void setActiveSeries(const QString &name);
  QString activeSeries() const { return active_; }
  QStringList seriesNames() const { return series_order_; }

signals:
  void activeSeriesChanged(const QString &name);

protected:
  void paintEvent(QPaintEvent *event) override;

private:
  QMap<QString, QVector<QPointF>> data_;
  QStringList series_order_;
  QString active_;
};
