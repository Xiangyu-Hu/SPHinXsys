#pragma once

#include <QDialog>

class QLabel;
class QProgressBar;

/** Startup splash: product name + short load tips. */
class SplashDialog : public QDialog {
  Q_OBJECT
public:
  explicit SplashDialog(QWidget *parent = nullptr);
  void setProgress(int percent, const QString &tip);

private:
  QLabel *tip_ = nullptr;
  QProgressBar *bar_ = nullptr;
};
