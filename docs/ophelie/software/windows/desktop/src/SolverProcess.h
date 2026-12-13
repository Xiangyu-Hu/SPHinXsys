#pragma once

#include <QObject>
#include <QProcess>
#include <QString>
#include <QStringList>

class SolverProcess : public QObject {
    Q_OBJECT
public:
    explicit SolverProcess(QObject *parent = nullptr);

    bool isRunning() const;
    bool wasStoppedByUser() const { return stoppedByUser_; }
    qint64 processId() const;
    void start(const QString &exe, const QStringList &args, const QString &workingDir, const QStringList &extraEnv);
    /** Stop cmd + solver child tree on Windows; mark as user cancel. */
    void stop();
    /** Kill leftover solver exes by image name (orphans after GUI crash / failed stop). */
    void killStrayByExeName(const QString &exePath);

signals:
    void logLine(const QString &line);
    void finished(int exitCode, QProcess::ExitStatus status);
    void failedToStart(const QString &error);

private:
    void killProcessTree(qint64 pid);

    QProcess process_;
    bool stoppedByUser_ = false;
    QString lastExePath_;
};
