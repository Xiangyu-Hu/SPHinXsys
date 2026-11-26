#include "PasswordDialog.h"

#include "AuthStore.h"

#include <QAbstractItemView>
#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QDialogButtonBox>
#include <QEasingCurve>
#include <QFormLayout>
#include <QGuiApplication>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QIcon>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QParallelAnimationGroup>
#include <QPropertyAnimation>
#include <QPushButton>
#include <QScreen>
#include <QShowEvent>
#include <QTableWidget>
#include <QTimer>
#include <QVBoxLayout>

namespace {
constexpr int kMaxUnlockFails = 5;
}  // namespace

bool PasswordDialog::gateOrPass(QWidget *parent) {
  AuthStore::migrateLegacySinglePasswordIfNeeded();
  if (!AuthStore::hasAnyUser()) {
    QMessageBox::information(
        parent, QStringLiteral("首次使用"),
        QStringLiteral("本机尚未注册账号。\n请先创建管理员用户名和密码（首位账号固定为管理员）。"));
    PasswordDialog dlg(BootstrapAdmin, parent);
    if (dlg.exec() != QDialog::Accepted || !AuthStore::hasAnyUser()) return false;
    return true;
  }
  PasswordDialog dlg(Unlock, parent);
  return dlg.exec() == QDialog::Accepted;
}

PasswordDialog::PasswordDialog(Mode mode, QWidget *parent) : QDialog(parent), mode_(mode) {
  setModal(true);
  setWindowFlags((windowFlags() | Qt::Dialog) & ~Qt::WindowContextHelpButtonHint);
  setWindowOpacity(1.0);
  {
    QIcon ic = QApplication::windowIcon();
    if (ic.isNull()) {
      ic.addFile(QStringLiteral(":/icons/ophelie_icon_64.png"));
      ic.addFile(QStringLiteral(":/icons/ophelie_icon_128.png"));
    }
    setWindowIcon(ic);
  }

  switch (mode_) {
    case Unlock:
      setWindowTitle(QStringLiteral("登录"));
      buildUnlock();
      break;
    case Register:
      setWindowTitle(QStringLiteral("注册账号"));
      buildRegister();
      break;
    case ChangeOwnPassword:
      setWindowTitle(QStringLiteral("修改我的密码"));
      buildChangeOwn();
      break;
    case BootstrapAdmin:
      setWindowTitle(QStringLiteral("注册管理员（首次使用）"));
      buildBootstrap();
      break;
    case ManageUsers:
      setWindowTitle(QStringLiteral("用户与权限"));
      buildManage();
      break;
  }

  if (auto *scr = QGuiApplication::primaryScreen()) {
    const QRect ag = scr->availableGeometry();
    move(ag.center() - QRect(QPoint(), sizeHint()).center());
  }
}

void PasswordDialog::applyRememberedUsername() {
  if (mode_ != Unlock || !user_edit_) return;
  const QString remembered = AuthStore::lastLoginUsername();
  if (remembered.isEmpty()) return;
  // 仅在用户尚未改动时填入，避免覆盖正在输入的内容
  if (user_edit_->text().trimmed().isEmpty() || !unlock_username_applied_) {
    user_edit_->setText(remembered);
    unlock_username_applied_ = true;
  }
}

void PasswordDialog::showEvent(QShowEvent *event) {
  QDialog::showEvent(event);
  if (mode_ == Unlock) {
    applyRememberedUsername();
    QTimer::singleShot(0, this, [this] {
      applyRememberedUsername();
      if (user_edit_ && !user_edit_->text().trimmed().isEmpty() && pass1_)
        pass1_->setFocus();
    });
  }
}

void PasswordDialog::buildUnlock() {
  resize(460, 260);
  auto *lay = new QVBoxLayout(this);
  hint_ = new QLabel(QStringLiteral("请输入用户名和密码。连续输错 5 次将关闭软件。"));
  hint_->setWordWrap(true);
  lay->addWidget(hint_);
  auto *form = new QFormLayout;
  user_edit_ = new QLineEdit;
  user_edit_->setPlaceholderText(QStringLiteral("用户名"));
  applyRememberedUsername();
  pass1_ = new QLineEdit;
  pass1_->setEchoMode(QLineEdit::Password);
  pass1_->setClearButtonEnabled(true);
  pass1_->setPlaceholderText(QStringLiteral("密码"));
  form->addRow(QStringLiteral("用户名"), user_edit_);
  form->addRow(QStringLiteral("密码"), pass1_);
  lay->addLayout(form);
  auto *btns = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
  btns->button(QDialogButtonBox::Ok)->setText(QStringLiteral("登录"));
  auto *reg = new QPushButton(QStringLiteral("注册新账号…"));
  btns->addButton(reg, QDialogButtonBox::ActionRole);
  lay->addWidget(btns);
  connect(btns, &QDialogButtonBox::rejected, this, &QDialog::reject);
  connect(reg, &QPushButton::clicked, this, [this] {
    PasswordDialog regdlg(Register, this);
    if (regdlg.exec() == QDialog::Accepted && !AuthStore::currentUsername().isEmpty()) {
      accept();
    }
  });
  connect(btns, &QDialogButtonBox::accepted, this, [this] {
    AuthUser u;
    if (AuthStore::authenticate(user_edit_->text(), pass1_->text(), &u)) {
      AuthStore::setCurrentSession(u);  // also remembers username for next login
      playUnlockExitThenAccept();
      return;
    }
    ++unlock_fails_;
    const int left = kMaxUnlockFails - unlock_fails_;
    if (left <= 0) {
      QMessageBox::critical(this, QStringLiteral("登录失败"),
                            QStringLiteral("已连续输错 5 次，软件将关闭。"));
      reject();
      QApplication::exit(1);
      return;
    }
    QMessageBox::warning(this, QStringLiteral("登录失败"),
                         QStringLiteral("用户名或密码不正确。还可尝试 %1 次。").arg(left));
    pass1_->clear();
    pass1_->setFocus();
  });
  if (!user_edit_->text().trimmed().isEmpty())
    pass1_->setFocus();
  else
    user_edit_->setFocus();
}

void PasswordDialog::buildRegister() {
  resize(520, 360);
  auto *lay = new QVBoxLayout(this);
  hint_ = new QLabel(
      QStringLiteral("新账号默认是「普通用户」。\n"
                     "若要注册为管理员，须勾选下方选项并输入**现有管理员**的密码。"));
  hint_->setWordWrap(true);
  lay->addWidget(hint_);
  auto *form = new QFormLayout;
  user_edit_ = new QLineEdit;
  pass1_ = new QLineEdit;
  pass1_->setEchoMode(QLineEdit::Password);
  pass2_ = new QLineEdit;
  pass2_->setEchoMode(QLineEdit::Password);
  as_admin_box_ = new QCheckBox(QStringLiteral("注册为管理员"));
  admin_pass_edit_ = new QLineEdit;
  admin_pass_edit_->setEchoMode(QLineEdit::Password);
  admin_pass_edit_->setEnabled(false);
  form->addRow(QStringLiteral("用户名"), user_edit_);
  form->addRow(QStringLiteral("密码"), pass1_);
  form->addRow(QStringLiteral("确认密码"), pass2_);
  form->addRow(as_admin_box_);
  form->addRow(QStringLiteral("现有管理员密码"), admin_pass_edit_);
  lay->addLayout(form);
  connect(as_admin_box_, &QCheckBox::toggled, admin_pass_edit_, &QWidget::setEnabled);
  auto *btns = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
  btns->button(QDialogButtonBox::Ok)->setText(QStringLiteral("注册并登录"));
  lay->addWidget(btns);
  connect(btns, &QDialogButtonBox::rejected, this, &QDialog::reject);
  connect(btns, &QDialogButtonBox::accepted, this, [this] {
    const QString name = user_edit_->text().trimmed();
    if (name.isEmpty() || pass1_->text().isEmpty()) {
      QMessageBox::warning(this, QStringLiteral("无效"), QStringLiteral("用户名和密码不能为空。"));
      return;
    }
    if (pass1_->text() != pass2_->text()) {
      QMessageBox::warning(this, QStringLiteral("不一致"), QStringLiteral("两次密码不一致。"));
      return;
    }
    for (const AuthUser &u : AuthStore::loadUsers()) {
      if (u.username.compare(name, Qt::CaseInsensitive) == 0) {
        QMessageBox::warning(this, QStringLiteral("已存在"), QStringLiteral("该用户名已被占用。"));
        return;
      }
    }
    QString role = QStringLiteral("user");
    if (as_admin_box_->isChecked()) {
      bool admin_ok = false;
      for (const AuthUser &u : AuthStore::loadUsers()) {
        if (u.role != QStringLiteral("admin")) continue;
        if (u.password_sha256 == AuthStore::hashPassword(admin_pass_edit_->text())) {
          admin_ok = true;
          break;
        }
      }
      if (!admin_ok) {
        QMessageBox::warning(this, QStringLiteral("校验失败"),
                             QStringLiteral("现有管理员密码不正确，无法注册管理员。"));
        return;
      }
      role = QStringLiteral("admin");
    }
    QString err;
    if (!AuthStore::upsertUser(name, pass1_->text(), role, &err)) {
      QMessageBox::warning(this, QStringLiteral("失败"), err);
      return;
    }
    AuthUser u;
    AuthStore::authenticate(name, pass1_->text(), &u);
    AuthStore::setCurrentSession(u);
    QMessageBox::information(
        this, QStringLiteral("注册成功"),
        QStringLiteral("已创建账号「%1」（%2）并登录。")
            .arg(name, AuthStore::roleLabel(role)));
    accept();
  });
}

void PasswordDialog::buildChangeOwn() {
  resize(440, 240);
  auto *lay = new QVBoxLayout(this);
  const QString who = AuthStore::currentUsername();
  hint_ = new QLabel(who.isEmpty()
                         ? QStringLiteral("当前未登录，无法改密。")
                         : QStringLiteral("当前用户：%1（%2）")
                               .arg(who, AuthStore::roleLabel(AuthStore::currentRole())));
  hint_->setWordWrap(true);
  lay->addWidget(hint_);
  auto *form = new QFormLayout;
  pass1_ = new QLineEdit;
  pass1_->setEchoMode(QLineEdit::Password);
  pass2_ = new QLineEdit;
  pass2_->setEchoMode(QLineEdit::Password);
  form->addRow(QStringLiteral("新密码"), pass1_);
  form->addRow(QStringLiteral("确认密码"), pass2_);
  lay->addLayout(form);
  auto *btns = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
  lay->addWidget(btns);
  connect(btns, &QDialogButtonBox::rejected, this, &QDialog::reject);
  connect(btns, &QDialogButtonBox::accepted, this, [this, who] {
    if (who.isEmpty()) {
      reject();
      return;
    }
    if (pass1_->text().isEmpty() || pass1_->text() != pass2_->text()) {
      QMessageBox::warning(this, QStringLiteral("无效"), QStringLiteral("请输入一致且非空的新密码。"));
      return;
    }
    QString err;
    if (!AuthStore::setPassword(who, pass1_->text(), &err)) {
      QMessageBox::warning(this, QStringLiteral("失败"), err);
      return;
    }
    QMessageBox::information(this, QStringLiteral("已保存"), QStringLiteral("密码已更新。"));
    accept();
  });
}

void PasswordDialog::buildBootstrap() {
  resize(500, 300);
  auto *lay = new QVBoxLayout(this);
  hint_ = new QLabel(
      QStringLiteral("本机首次使用：请注册管理员账号。\n"
                     "账号只保存在本机用户配置，不会打进安装包。"));
  hint_->setWordWrap(true);
  lay->addWidget(hint_);
  auto *form = new QFormLayout;
  user_edit_ = new QLineEdit(QStringLiteral("admin"));
  pass1_ = new QLineEdit;
  pass1_->setEchoMode(QLineEdit::Password);
  pass2_ = new QLineEdit;
  pass2_->setEchoMode(QLineEdit::Password);
  form->addRow(QStringLiteral("管理员用户名"), user_edit_);
  form->addRow(QStringLiteral("密码"), pass1_);
  form->addRow(QStringLiteral("确认密码"), pass2_);
  lay->addLayout(form);
  auto *btns = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
  btns->button(QDialogButtonBox::Ok)->setText(QStringLiteral("注册并进入"));
  lay->addWidget(btns);
  connect(btns, &QDialogButtonBox::rejected, this, &QDialog::reject);
  connect(btns, &QDialogButtonBox::accepted, this, [this] {
    if (user_edit_->text().trimmed().isEmpty() || pass1_->text().isEmpty() ||
        pass1_->text() != pass2_->text()) {
      QMessageBox::warning(this, QStringLiteral("无效"), QStringLiteral("请填写一致且非空的用户名与密码。"));
      return;
    }
    QString err;
    if (!AuthStore::upsertUser(user_edit_->text(), pass1_->text(), QStringLiteral("admin"), &err)) {
      QMessageBox::warning(this, QStringLiteral("失败"), err);
      return;
    }
    AuthUser u;
    AuthStore::authenticate(user_edit_->text(), pass1_->text(), &u);
    AuthStore::setCurrentSession(u);
    accept();
  });
}

void PasswordDialog::buildManage() {
  resize(640, 420);
  auto *lay = new QVBoxLayout(this);
  hint_ = new QLabel(
      QStringLiteral("管理员可添加用户并指定身份。\n"
                     "· 管理员：用户管理 + 全部计算功能\n"
                     "· 普通用户：前处理/计算/后处理；只能改自己的密码"));
  hint_->setWordWrap(true);
  lay->addWidget(hint_);
  table_ = new QTableWidget(0, 2);
  table_->setHorizontalHeaderLabels({QStringLiteral("用户名"), QStringLiteral("身份")});
  table_->horizontalHeader()->setStretchLastSection(true);
  table_->setSelectionBehavior(QAbstractItemView::SelectRows);
  table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
  lay->addWidget(table_, 1);
  auto *form = new QFormLayout;
  user_edit_ = new QLineEdit;
  pass1_ = new QLineEdit;
  pass1_->setEchoMode(QLineEdit::Password);
  role_box_ = new QComboBox;
  role_box_->addItem(QStringLiteral("普通用户"), QStringLiteral("user"));
  role_box_->addItem(QStringLiteral("管理员"), QStringLiteral("admin"));
  form->addRow(QStringLiteral("用户名"), user_edit_);
  form->addRow(QStringLiteral("密码"), pass1_);
  form->addRow(QStringLiteral("身份"), role_box_);
  lay->addLayout(form);
  auto *row = new QHBoxLayout;
  auto *add_btn = new QPushButton(QStringLiteral("添加 / 更新"));
  auto *del_btn = new QPushButton(QStringLiteral("删除所选"));
  auto *close_btn = new QPushButton(QStringLiteral("关闭"));
  row->addWidget(add_btn);
  row->addWidget(del_btn);
  row->addStretch(1);
  row->addWidget(close_btn);
  lay->addLayout(row);
  reloadUserTable();
  connect(close_btn, &QPushButton::clicked, this, &QDialog::accept);
  connect(add_btn, &QPushButton::clicked, this, [this] {
    QString err;
    if (!AuthStore::upsertUser(user_edit_->text(), pass1_->text(), role_box_->currentData().toString(),
                               &err)) {
      QMessageBox::warning(this, QStringLiteral("失败"), err);
      return;
    }
    pass1_->clear();
    reloadUserTable();
  });
  connect(del_btn, &QPushButton::clicked, this, [this] {
    const auto items = table_->selectedItems();
    if (items.isEmpty()) return;
    const QString name = table_->item(items.first()->row(), 0)->text();
    if (QMessageBox::question(this, QStringLiteral("确认删除"),
                              QStringLiteral("删除用户「%1」？").arg(name)) != QMessageBox::Yes)
      return;
    QString err;
    if (!AuthStore::removeUser(name, &err)) {
      QMessageBox::warning(this, QStringLiteral("失败"), err);
      return;
    }
    reloadUserTable();
  });
  connect(table_, &QTableWidget::itemSelectionChanged, this, [this] {
    const auto items = table_->selectedItems();
    if (items.isEmpty()) return;
    const int r = items.first()->row();
    user_edit_->setText(table_->item(r, 0)->text());
    const int i = role_box_->findData(table_->item(r, 1)->data(Qt::UserRole));
    if (i >= 0) role_box_->setCurrentIndex(i);
  });
}

void PasswordDialog::reloadUserTable() {
  if (!table_) return;
  const auto users = AuthStore::loadUsers();
  table_->setRowCount(users.size());
  for (int i = 0; i < users.size(); ++i) {
    auto *name = new QTableWidgetItem(users[i].username);
    auto *role = new QTableWidgetItem(AuthStore::roleLabel(users[i].role));
    role->setData(Qt::UserRole, users[i].role);
    table_->setItem(i, 0, name);
    table_->setItem(i, 1, role);
  }
}

void PasswordDialog::playUnlockExitThenAccept() {
  setEnabled(false);
  auto *group = new QParallelAnimationGroup(this);
  auto *fade = new QPropertyAnimation(this, "windowOpacity", group);
  fade->setDuration(700);
  fade->setStartValue(1.0);
  fade->setEndValue(0.0);
  fade->setEasingCurve(QEasingCurve::InCubic);
  auto *slide = new QPropertyAnimation(this, "pos", group);
  slide->setDuration(700);
  const QPoint start = pos();
  slide->setStartValue(start);
  slide->setEndValue(QPoint(start.x(), start.y() - height()));
  slide->setEasingCurve(QEasingCurve::InCubic);
  group->addAnimation(fade);
  group->addAnimation(slide);
  connect(group, &QParallelAnimationGroup::finished, this, [this] { accept(); });
  group->start(QAbstractAnimation::DeleteWhenStopped);
}
