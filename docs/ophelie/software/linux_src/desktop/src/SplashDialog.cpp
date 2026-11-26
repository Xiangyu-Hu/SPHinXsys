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

  auto *brand_row = new QHBoxLayout;
  brand_row->setSpacing(14);
  auto *icon = new QLabel;
  QPixmap px(QStringLiteral(":/icons/ophelie_icon_128.png"));
  if (px.isNull()) px = QPixmap(QStringLiteral(":/icons/ophelie_icon.png"));
  if (!px.isNull()) {
    icon->setPixmap(px.scaled(72, 72, Qt::KeepAspectRatio, Qt::SmoothTransformation));
    icon->setFixedSize(72, 72);
  }
  brand_row->addWidget(icon, 0, Qt::AlignVCenter);
  auto *brand_col = new QVBoxLayout;
  brand_col->setSpacing(2);
  auto *brand = new QLabel(QStringLiteral("OPHELIE"));
  brand->setStyleSheet(QStringLiteral("font-size:18px;letter-spacing:4px;color:#8fb7d4;"));
  brand_col->addWidget(brand);
  auto *brand_sub = new QLabel(QStringLiteral("冷坩埚数值模拟"));
  brand_sub->setStyleSheet(QStringLiteral("color:#9aa8b8;font-size:12px;"));
  brand_col->addWidget(brand_sub);
  brand_row->addLayout(brand_col, 1);
  lay->addLayout(brand_row);

  auto *title = new QLabel(QStringLiteral("冷坩埚数值模拟统一计算软件"));
  title->setWordWrap(true);
  title->setStyleSheet(QStringLiteral("font-size:26px;font-weight:600;"));
  lay->addWidget(title);

  auto *sub = new QLabel(QStringLiteral("Cold Crucible Unified Simulation Desktop"));
  sub->setStyleSheet(QStringLiteral("color:#9aa8b8;font-size:12px;"));
  lay->addWidget(sub);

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
  auto *foot = new QLabel(QStringLiteral("原件 / 产品名：冷坩埚数值模拟统一计算软件"));
  foot->setStyleSheet(QStringLiteral("color:#6f7f90;font-size:11px;"));
  lay->addWidget(foot);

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
