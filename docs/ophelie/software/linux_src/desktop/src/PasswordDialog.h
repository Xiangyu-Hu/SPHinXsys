#pragma once

#include <QDialog>
#include <QString>

class QCheckBox;
class QComboBox;
class QLineEdit;
class QLabel;
class QTableWidget;

/** Login / register / password / user-admin. Accounts = local QSettings only. */
class PasswordDialog : public QDialog {
  Q_OBJECT
public:
  enum Mode {
    Unlock,             // login
    Register,           // self-register (default user; admin needs existing admin password)
    ChangeOwnPassword,
    BootstrapAdmin,     // first-run: create first admin (required)
    ManageUsers
  };

  explicit PasswordDialog(Mode mode, QWidget *parent = nullptr);

  /**
   * First install: force create administrator.
   * Afterwards: require login (register available from login dialog).
   */
  static bool gateOrPass(QWidget *parent);

protected:
  void showEvent(QShowEvent *event) override;

private:
  void playUnlockExitThenAccept();
  void buildUnlock();
  void buildRegister();
  void buildChangeOwn();
  void buildBootstrap();
  void buildManage();
  void reloadUserTable();
  void applyRememberedUsername();

  Mode mode_;
  int unlock_fails_ = 0;
  bool unlock_username_applied_ = false;
  QLineEdit *user_edit_ = nullptr;
  QLineEdit *pass1_ = nullptr;
  QLineEdit *pass2_ = nullptr;
  QLineEdit *admin_pass_edit_ = nullptr;
  QCheckBox *as_admin_box_ = nullptr;
  QComboBox *role_box_ = nullptr;
  QLabel *hint_ = nullptr;
  QTableWidget *table_ = nullptr;
};
