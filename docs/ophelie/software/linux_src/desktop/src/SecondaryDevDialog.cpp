#include "SecondaryDevDialog.h"

#include <QCoreApplication>
#include <QDateTime>
#include <QDialogButtonBox>
#include <QEventLoop>
#include <QFileDialog>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLabel>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QProcess>
#include <QPushButton>
#include <QVBoxLayout>

SecondaryDevDialog::SecondaryDevDialog(const QString &solverPath, QWidget *parent)
    : QDialog(parent), solver_path_(solverPath) {
  setWindowTitle(QStringLiteral("二次开发（浮力 / 桨本构）"));
  setMinimumSize(640, 480);
  resize(720, 560);

  auto *root = new QVBoxLayout(this);
  auto *hint = new QLabel(
      QStringLiteral(
          "流程与 Fluent UDF 类似，但 OPHELIE 在编译期把自定义代码编进求解器：\n"
          "① 导出官方模板 → ② 只改 CLIENT SECONDARY DEVELOPMENT 区域 → "
          "③ 导入并应用 → ④ 重新编译 → ⑤ 工况里选「自定义浮力/本构」再计算。\n"
          "浮力重编 nc_run；桨本构重编 stir_f0 / stir_f1。需本机有 OPHELIE_BUILD 源码构建树。"));
  hint->setWordWrap(true);
  root->addWidget(hint);

  auto *steps = new QGroupBox(QStringLiteral("操作"));
  auto *sl = new QVBoxLayout(steps);
  export_btn_ = new QPushButton(QStringLiteral("① 导出官方模板到文件夹…"));
  import_b_btn_ = new QPushButton(QStringLiteral("②a 导入并应用 · 浮力模板 (.h)…"));
  import_c_btn_ = new QPushButton(QStringLiteral("②b 导入并应用 · 桨本构模板 (.h)…"));
  rebuild_b_btn_ = new QPushButton(QStringLiteral("③a 重新编译 · 自然对流求解器 (nc_run)"));
  rebuild_c_btn_ = new QPushButton(QStringLiteral("③b 重新编译 · 搅拌求解器 (stir_f0/f1)"));
  status_btn_ = new QPushButton(QStringLiteral("查看槽文件与目标状态"));
  sl->addWidget(export_btn_);
  sl->addWidget(import_b_btn_);
  sl->addWidget(import_c_btn_);
  sl->addWidget(rebuild_b_btn_);
  sl->addWidget(rebuild_c_btn_);
  sl->addWidget(status_btn_);
  root->addWidget(steps);

  log_ = new QPlainTextEdit;
  log_->setReadOnly(true);
  log_->setPlaceholderText(QStringLiteral("操作日志…"));
  root->addWidget(log_, 1);

  auto *box = new QDialogButtonBox(QDialogButtonBox::Close);
  connect(box, &QDialogButtonBox::rejected, this, &QDialog::reject);
  connect(box, &QDialogButtonBox::accepted, this, &QDialog::accept);
  root->addWidget(box);

  connect(export_btn_, &QPushButton::clicked, this, &SecondaryDevDialog::onExport);
  connect(import_b_btn_, &QPushButton::clicked, this, &SecondaryDevDialog::onImportBuoyancy);
  connect(import_c_btn_, &QPushButton::clicked, this, &SecondaryDevDialog::onImportConstitutive);
  connect(rebuild_b_btn_, &QPushButton::clicked, this, &SecondaryDevDialog::onRebuildBuoyancy);
  connect(rebuild_c_btn_, &QPushButton::clicked, this, &SecondaryDevDialog::onRebuildConstitutive);
  connect(status_btn_, &QPushButton::clicked, this, &SecondaryDevDialog::onRefreshStatus);

  if (solver_path_.isEmpty()) {
    appendLog(QStringLiteral("错误：未找到 coldcrucible-solver，无法二次开发。"));
    export_btn_->setEnabled(false);
    import_b_btn_->setEnabled(false);
    import_c_btn_->setEnabled(false);
    rebuild_b_btn_->setEnabled(false);
    rebuild_c_btn_->setEnabled(false);
    status_btn_->setEnabled(false);
  }
}

void SecondaryDevDialog::appendLog(const QString &line) {
  log_->appendPlainText(line);
}

QString SecondaryDevDialog::runSolverJson(const QStringList &args, int *exitCode, int timeoutMs) {
  QProcess proc;
  proc.setProcessChannelMode(QProcess::MergedChannels);
  proc.start(solver_path_, args);
  if (!proc.waitForStarted(10000)) {
    if (exitCode) *exitCode = -1;
    return QStringLiteral("无法启动: %1").arg(proc.errorString());
  }
  const qint64 deadline = QDateTime::currentMSecsSinceEpoch() + timeoutMs;
  while (!proc.waitForFinished(200)) {
    QCoreApplication::processEvents(QEventLoop::AllEvents, 50);
    if (proc.state() == QProcess::NotRunning) break;
    if (QDateTime::currentMSecsSinceEpoch() > deadline) {
      proc.kill();
      proc.waitForFinished(3000);
      if (exitCode) *exitCode = -2;
      return QStringLiteral("超时（>%1 s）").arg(timeoutMs / 1000);
    }
  }
  if (exitCode) *exitCode = proc.exitCode();
  return QString::fromLocal8Bit(proc.readAllStandardOutput() + proc.readAllStandardError());
}

void SecondaryDevDialog::onExport() {
  const QString dir = QFileDialog::getExistingDirectory(this, QStringLiteral("选择导出目录"));
  if (dir.isEmpty()) return;
  int rc = 0;
  appendLog(QStringLiteral("导出模板 → %1").arg(dir));
  const QString out =
      runSolverJson({QStringLiteral("secondary-dev"), QStringLiteral("export"), QStringLiteral("--output"), dir}, &rc,
                    60000);
  appendLog(out.trimmed());
  if (rc == 0) {
    QMessageBox::information(this, QStringLiteral("导出成功"),
                             QStringLiteral("已写入模板与 README。请只改 CLIENT SECONDARY DEVELOPMENT 区域后导入。"));
  } else {
    QMessageBox::warning(this, QStringLiteral("导出失败"), out.right(800));
  }
}

void SecondaryDevDialog::importKind(const QString &kind, const QString &title) {
  const QString path = QFileDialog::getOpenFileName(this, title, {}, QStringLiteral("C++ 头文件 (*.h *.hpp);;所有文件 (*)"));
  if (path.isEmpty()) return;
  int rc = 0;
  appendLog(QStringLiteral("导入 %1 ← %2").arg(kind, path));
  const QString out = runSolverJson({QStringLiteral("secondary-dev"), QStringLiteral("import"), QStringLiteral("--kind"),
                                     kind, QStringLiteral("--file"), path},
                                    &rc, 60000);
  appendLog(out.trimmed());
  const auto doc = QJsonDocument::fromJson(out.toUtf8());
  const auto o = doc.object();
  if (rc == 0 && o.value(QStringLiteral("ok")).toBool()) {
    QMessageBox::information(
        this, QStringLiteral("已应用"),
        QStringLiteral("槽文件已更新。下一步：点「重新编译」对应求解器，再在工况里选「自定义」。"));
  } else {
    const QString hint = o.value(QStringLiteral("hint")).toString();
    QMessageBox::warning(this, QStringLiteral("导入失败"), hint.isEmpty() ? out.right(800) : hint);
  }
}

void SecondaryDevDialog::onImportBuoyancy() {
  importKind(QStringLiteral("buoyancy"), QStringLiteral("选择浮力模板 .h"));
}

void SecondaryDevDialog::onImportConstitutive() {
  importKind(QStringLiteral("constitutive"), QStringLiteral("选择桨本构模板 .h"));
}

void SecondaryDevDialog::rebuildKind(const QString &kind) {
  const auto ans = QMessageBox::question(
      this, QStringLiteral("重新编译"),
      QStringLiteral("将调用 cmake 重编求解器（可能数分钟）。求解进行中请勿操作。继续？"),
      QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes);
  if (ans != QMessageBox::Yes) return;

  export_btn_->setEnabled(false);
  import_b_btn_->setEnabled(false);
  import_c_btn_->setEnabled(false);
  rebuild_b_btn_->setEnabled(false);
  rebuild_c_btn_->setEnabled(false);
  status_btn_->setEnabled(false);

  appendLog(QStringLiteral("开始重编 kind=%1 …").arg(kind));
  int rc = 0;
  // Rebuild can be long on cold machines.
  const QString out = runSolverJson(
      {QStringLiteral("secondary-dev"), QStringLiteral("rebuild"), QStringLiteral("--kind"), kind}, &rc,
      30 * 60 * 1000);

  export_btn_->setEnabled(true);
  import_b_btn_->setEnabled(true);
  import_c_btn_->setEnabled(true);
  rebuild_b_btn_->setEnabled(true);
  rebuild_c_btn_->setEnabled(true);
  status_btn_->setEnabled(true);

  appendLog(out.trimmed());
  const auto doc = QJsonDocument::fromJson(out.toUtf8());
  const auto o = doc.object();
  if (rc == 0 && o.value(QStringLiteral("ok")).toBool()) {
    const QString sel = o.value(QStringLiteral("ui_select")).toString();
    QMessageBox::information(
        this, QStringLiteral("编译成功"),
        QStringLiteral("求解器已更新。请在参数里选「自定义」，然后保存并开始计算。\n%1").arg(sel));
  } else {
    const QString hint = o.value(QStringLiteral("hint")).toString();
    const QString err = o.value(QStringLiteral("stderr_tail")).toString();
    QMessageBox::critical(this, QStringLiteral("编译失败"),
                          hint.isEmpty() ? (err.isEmpty() ? out.right(1200) : err.right(1200)) : hint);
  }
}

void SecondaryDevDialog::onRebuildBuoyancy() { rebuildKind(QStringLiteral("buoyancy")); }

void SecondaryDevDialog::onRebuildConstitutive() { rebuildKind(QStringLiteral("constitutive")); }

void SecondaryDevDialog::onRefreshStatus() {
  int rc = 0;
  const QString out =
      runSolverJson({QStringLiteral("secondary-dev"), QStringLiteral("status")}, &rc, 30000);
  appendLog(out.trimmed());
}
