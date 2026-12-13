#pragma once

#include <QDialog>
#include <QJsonObject>
#include <QString>

class QPlainTextEdit;
class QPushButton;

/** 甲方二次开发：在软件内导出模板、导入 .h、触发 cmake 重编 nc_run / stir。 */
class SecondaryDevDialog : public QDialog {
  Q_OBJECT
public:
  explicit SecondaryDevDialog(const QString &solverPath, QWidget *parent = nullptr);

private:
  void appendLog(const QString &line);
  /** Extract the final {"ok":…} report from mixed event/log/JSON stdout. */
  static QJsonObject parseReportJson(const QString &out);
  QString runSolverJson(const QStringList &args, int *exitCode, int timeoutMs = 120000);
  bool exportTemplatesFallback(const QString &outDir, QString *error) const;
  void onExport();
  void onImportBuoyancy();
  void onImportConstitutive();
  void onRebuildBuoyancy();
  void onRebuildConstitutive();
  void onRefreshStatus();
  void importKind(const QString &kind, const QString &title);
  void rebuildKind(const QString &kind);

  QString solver_path_;
  QPlainTextEdit *log_ = nullptr;
  QPushButton *export_btn_ = nullptr;
  QPushButton *import_b_btn_ = nullptr;
  QPushButton *import_c_btn_ = nullptr;
  QPushButton *rebuild_b_btn_ = nullptr;
  QPushButton *rebuild_c_btn_ = nullptr;
  QPushButton *status_btn_ = nullptr;
};
