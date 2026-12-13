#include "MainWindow.h"

#include <QApplication>
#include <QIcon>
#include <QSurfaceFormat>
#include <QVTKOpenGLNativeWidget.h>

int main(int argc, char *argv[]) {
    // Required for VTK + Qt OpenGL widget.
    QSurfaceFormat::setDefaultFormat(QVTKOpenGLNativeWidget::defaultFormat());

    QApplication app(argc, argv);
    QApplication::setApplicationName(QString::fromUtf8("冷坩埚数值模拟统一计算软件"));
    QApplication::setOrganizationName(QString::fromUtf8("冷坩埚"));
    QApplication::setWindowIcon(QIcon(QStringLiteral(":/app_icon.png")));

    MainWindow w;
    w.setWindowIcon(QIcon(QStringLiteral(":/app_icon.png")));
    w.show();
    return app.exec();
}
