#include "SolverProcess.h"

#include <QCoreApplication>
#include <QDateTime>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QTextStream>

#ifdef Q_OS_WIN
#include <QProcess>
#endif

SolverProcess::SolverProcess(QObject *parent) : QObject(parent) {
    connect(&process_, &QProcess::readyReadStandardOutput, this, [this]() {
        const auto bytes = process_.readAllStandardOutput();
        for (const auto &line : QString::fromLocal8Bit(bytes).split('\n', Qt::SkipEmptyParts))
            emit logLine(line.trimmed());
    });
    connect(&process_, &QProcess::readyReadStandardError, this, [this]() {
        const auto bytes = process_.readAllStandardError();
        for (const auto &line : QString::fromLocal8Bit(bytes).split('\n', Qt::SkipEmptyParts))
            emit logLine("[stderr] " + line.trimmed());
    });
    connect(&process_, qOverload<int, QProcess::ExitStatus>(&QProcess::finished), this,
            [this](int code, QProcess::ExitStatus st) { emit finished(code, st); });
    connect(&process_, &QProcess::errorOccurred, this, [this](QProcess::ProcessError e) {
        if (e == QProcess::FailedToStart)
            emit failedToStart(process_.errorString());
    });
}

bool SolverProcess::isRunning() const {
    return process_.state() != QProcess::NotRunning;
}

qint64 SolverProcess::processId() const {
    return process_.processId();
}

void SolverProcess::killProcessTree(qint64 pid) {
    if (pid <= 0)
        return;
#ifdef Q_OS_WIN
    // cmd.exe launches the solver as a child; terminate() alone can leave the exe running.
    QProcess killer;
    killer.start("taskkill", QStringList() << "/PID" << QString::number(pid) << "/T" << "/F");
    killer.waitForFinished(8000);
    emit logLine(QString::fromUtf8("已结束进程树 PID=%1（taskkill /T /F）").arg(pid));
#else
    Q_UNUSED(pid);
#endif
}

void SolverProcess::killStrayByExeName(const QString &exePath) {
#ifdef Q_OS_WIN
    const QString name = QFileInfo(exePath).fileName();
    if (name.isEmpty())
        return;
    QProcess killer;
    killer.start("taskkill", QStringList() << "/IM" << name << "/T" << "/F");
    killer.waitForFinished(8000);
    const QString out = QString::fromLocal8Bit(killer.readAllStandardOutput() + killer.readAllStandardError()).trimmed();
    if (!out.isEmpty())
        emit logLine(QString::fromUtf8("清理残留进程 %1：%2").arg(name, out.left(200)));
#else
    Q_UNUSED(exePath);
#endif
}

void SolverProcess::start(const QString &exe, const QStringList &args, const QString &workingDir,
                          const QStringList &extraEnv) {
    if (isRunning())
        return;
    stoppedByUser_ = false;
    lastExePath_ = exe;
    // Avoid "stuck" when a previous relax/run orphan survived stop/GUI restart.
    killStrayByExeName(exe);

    QProcessEnvironment env = QProcessEnvironment::systemEnvironment();
    for (const auto &kv : extraEnv) {
        const auto parts = kv.split('=');
        if (parts.size() >= 2)
            env.insert(parts[0], parts.mid(1).join('='));
    }
    env.insert("SPHINXSYS_SYCL_DEVICE", "cpu");
    env.remove("ONEAPI_DEVICE_SELECTOR");

    process_.setProcessEnvironment(env);
    process_.setWorkingDirectory(workingDir);
    process_.setProcessChannelMode(QProcess::MergedChannels);

#ifdef Q_OS_WIN
    const QString setvars = QStringLiteral("C:/Program Files (x86)/Intel/oneAPI/setvars.bat");
    const QString nativeExe = QDir::toNativeSeparators(exe);
    const QString nativeCwd = QDir::toNativeSeparators(workingDir);

    if (QFileInfo::exists(setvars)) {
        const QString batPath = QDir::temp().filePath(
            QString("ophelie_run_%1_%2.bat")
                .arg(QCoreApplication::applicationPid())
                .arg(QDateTime::currentMSecsSinceEpoch()));
        QFile bat(batPath);
        if (bat.open(QIODevice::WriteOnly | QIODevice::Truncate | QIODevice::Text)) {
            QTextStream out(&bat);
            out << "@echo off\r\n";
            out << "call \"" << QDir::toNativeSeparators(setvars) << "\" intel64 >nul\r\n";
            out << "if errorlevel 1 (\r\n";
            out << "  echo [ophelie] setvars.bat failed\r\n";
            out << "  exit /b 1\r\n";
            out << ")\r\n";
            out << "set SPHINXSYS_SYCL_DEVICE=cpu\r\n";
            for (const auto &kv : extraEnv) {
                const auto parts = kv.split('=');
                if (parts.size() >= 2)
                    out << "set " << parts[0] << "=" << parts.mid(1).join('=') << "\r\n";
            }
            out << "cd /d \"" << nativeCwd << "\"\r\n";
            out << "echo [ophelie] launching solver (stdout piped to GUI)...\r\n";
            out << "\"" << nativeExe << "\"";
            for (const auto &a : args) {
                if (a.contains(' ') || a.contains('&') || a.contains('|') || a.contains('('))
                    out << " \"" << a << "\"";
                else
                    out << " " << a;
            }
            out << "\r\n";
            bat.close();

            emit logLine(QString::fromUtf8("启动求解器（先加载 oneAPI setvars，可能需十几秒）…"));
            emit logLine("EXE: " + nativeExe);
            emit logLine("CWD: " + nativeCwd);
            emit logLine("ARGS: " + args.join(' '));
            process_.start("cmd.exe", QStringList() << "/c" << batPath);
            return;
        }
    }

    emit logLine("CMD: " + nativeExe + " " + args.join(' ') + " (no setvars)");
    process_.start(nativeExe, args);
#else
    emit logLine("CMD: " + exe + " " + args.join(' '));
    process_.start(exe, args);
#endif
}

void SolverProcess::stop() {
    stoppedByUser_ = true;
    const qint64 pid = process_.processId();
    emit logLine(QString::fromUtf8("用户请求停止（PID=%1）…").arg(pid));
#ifdef Q_OS_WIN
    if (pid > 0)
        killProcessTree(pid);
    if (!lastExePath_.isEmpty())
        killStrayByExeName(lastExePath_);
    if (isRunning()) {
        process_.kill();
        process_.waitForFinished(3000);
    }
#else
    if (!isRunning())
        return;
    process_.terminate();
    if (!process_.waitForFinished(5000))
        process_.kill();
#endif
}
