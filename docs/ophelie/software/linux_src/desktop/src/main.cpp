#include "AuthStore.h"
#include "MainWindow.h"
#include "PasswordDialog.h"
#include "SplashDialog.h"

#include <QApplication>
#include <QCoreApplication>
#include <QIcon>
#include <QObject>
#include <QSurfaceFormat>
#include <QThread>
#include <QTimer>

#include <QVTKOpenGLNativeWidget.h>

namespace {
QIcon loadAppIcon() {
  QIcon icon;
  // Multi-size so title bar / task switcher / Alt-Tab pick a sharp pixmap on Linux.
  const char *paths[] = {":/icons/ophelie_icon_32.png",  ":/icons/ophelie_icon_48.png",
                         ":/icons/ophelie_icon_64.png",  ":/icons/ophelie_icon_128.png",
                         ":/icons/ophelie_icon_256.png", ":/icons/ophelie_icon.png"};
  for (const char *p : paths) icon.addFile(QString::fromUtf8(p));
  if (icon.isNull()) icon = QIcon(QStringLiteral(":/icons/ophelie_icon.png"));
  return icon;
}
}  // namespace

int main(int argc, char *argv[]) {
  // Required by VTK Qt widgets; also keeps dialogs shareable when GL works.
  QCoreApplication::setAttribute(Qt::AA_ShareOpenGLContexts);
  QSurfaceFormat::setDefaultFormat(QVTKOpenGLNativeWidget::defaultFormat());
  QApplication app(argc, argv);
  // ASCII desktop id — required for Wayland/GNOME to match .desktop + StartupWMClass.
  QApplication::setApplicationName(QStringLiteral("ophelie-desktop"));
  QApplication::setApplicationDisplayName(QStringLiteral("冷坩埚数值模拟统一计算软件"));
  QApplication::setOrganizationName(QStringLiteral("ColdCrucible"));
  QApplication::setDesktopFileName(QStringLiteral("ophelie-desktop"));
  const QIcon app_icon = loadAppIcon();
  QApplication::setWindowIcon(app_icon);

  SplashDialog splash;
  splash.setWindowIcon(app_icon);
  splash.show();
  splash.setProgress(10, QStringLiteral("加载界面组件…"));
  QThread::msleep(180);
  splash.setProgress(35, QStringLiteral("初始化 OpenGL / VTK 视窗…"));
  QThread::msleep(180);
  splash.setProgress(55, QStringLiteral("读取本机配置…"));
  QThread::msleep(120);
  splash.setProgress(75, QStringLiteral("准备求解器入口…"));
  QThread::msleep(120);
  splash.setProgress(90, QStringLiteral("即将进入主界面…"));
  QThread::msleep(100);
  splash.setProgress(100, QStringLiteral("启动完成"));
  splash.close();

  if (!PasswordDialog::gateOrPass(nullptr)) return 0;

  MainWindow w;
  w.setWindowIcon(app_icon);
  w.show();
  // 退出时再写一次当前用户名，确保下次登录框能带出
  QObject::connect(&app, &QCoreApplication::aboutToQuit, &app, [] {
    const QString u = AuthStore::currentUsername();
    if (!u.isEmpty()) AuthStore::setLastLoginUsername(u);
  });
  return app.exec();
}
