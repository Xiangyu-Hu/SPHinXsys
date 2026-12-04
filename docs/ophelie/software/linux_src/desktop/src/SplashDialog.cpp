#include "SplashDialog.h"

#include <QApplication>
#include <QGuiApplication>
#include <QHBoxLayout>
#include <QIcon>
#include <QLabel>
#include <QPixmap>
#include <QProgressBar>
#include <QScreen>
#include <QVBoxLayout>

SplashDialog::SplashDialog(QWidget *parent) : QDialog(parent) {
  setWindowFlags(Qt::SplashScreen | Qt::FramelessWindowHint | Qt::WindowStaysOnTopHint);
  setModal(true);
  setFixedSize(560, 360);
  setWindowIcon(QApplication::windowIcon());
  setStyleSheet(QStringLiteral(
      "QDialog{background:qlineargradient(x1:0,y1:0,x2:1,y2:1,stop:0 #1a2332,stop:1 #0d121a);}"
      "QLabel{color:#e8eef6;}"
      "QProgressBar{border:1px solid #3a4658;border-radius:3px;background:#121820;text-align:center;color:#cfd8e3;}"
      "QProgressBar::chunk{background:#3d7ea6;}"));

  auto *lay = new QVBoxLayout(this);
  lay->setContentsMargins(36, 28, 36, 28);
  lay->setSpacing(10);

  auto *title = new QLabel(QStringLiteral("冷坩埚数值模拟统一计算软件"));
  title->setWordWrap(true);
  title->setAlignment(Qt::AlignCenter);
  title->setStyleSheet(QStringLiteral("font-size:26px;font-weight:600;"));
  lay->addWidget(title);

  lay->addSpacing(18);
  tip_ = new QLabel(QStringLiteral("正在启动…"));
  tip_->setWordWrap(true);
  tip_->setStyleSheet(QStringLiteral("color:#c5d0dc;"));
  lay->addWidget(tip_);

  bar_ = new QProgressBar;
  bar_->setRange(0, 100);
  bar_->setValue(0);
  bar_->setTextVisible(true);
  lay->addWidget(bar_);

  lay->addStretch();

  if (auto *scr = QGuiApplication::primaryScreen()) {
    const QRect ag = scr->availableGeometry();
    move(ag.center() - rect().center());
  }
}

void SplashDialog::setProgress(int percent, const QString &tip) {
  if (bar_) bar_->setValue(qBound(0, percent, 100));
  if (tip_ && !tip.isEmpty()) tip_->setText(tip);
  QApplication::processEvents();
}
