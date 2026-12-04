#include "AuthStore.h"

#include <QCryptographicHash>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSettings>

namespace {
constexpr const char *kOrg = "ColdCrucible";
constexpr const char *kApp = "ColdCrucibleDesktop";
constexpr const char *kUsersKey = "security/users_json";
constexpr const char *kLegacyKey = "security/password_sha256";
constexpr const char *kLastUserKey = "security/last_login_username";

QString g_user;
QString g_role;
}  // namespace

QString AuthStore::hashPassword(const QString &plain) {
  const QByteArray dig =
      QCryptographicHash::hash(plain.toUtf8(), QCryptographicHash::Sha256).toHex();
  return QString::fromLatin1(dig);
}

QVector<AuthUser> AuthStore::loadUsers() {
  migrateLegacySinglePasswordIfNeeded();
  QSettings s(kOrg, kApp);
  const QByteArray raw = s.value(QString::fromUtf8(kUsersKey)).toByteArray();
  QVector<AuthUser> out;
  if (raw.isEmpty()) return out;
  const QJsonDocument doc = QJsonDocument::fromJson(raw);
  if (!doc.isArray()) return out;
  for (const QJsonValue &v : doc.array()) {
    const QJsonObject o = v.toObject();
    AuthUser u;
    u.username = o.value(QStringLiteral("username")).toString().trimmed();
    u.password_sha256 = o.value(QStringLiteral("password_sha256")).toString();
    u.role = o.value(QStringLiteral("role")).toString(QStringLiteral("user")).trimmed().toLower();
    if (u.role != QStringLiteral("admin")) u.role = QStringLiteral("user");
    if (!u.username.isEmpty() && !u.password_sha256.isEmpty()) out.push_back(u);
  }
  return out;
}

bool AuthStore::saveUsers(const QVector<AuthUser> &users) {
  QJsonArray arr;
  for (const AuthUser &u : users) {
    if (u.username.trimmed().isEmpty() || u.password_sha256.isEmpty()) continue;
    QJsonObject o;
    o.insert(QStringLiteral("username"), u.username.trimmed());
    o.insert(QStringLiteral("password_sha256"), u.password_sha256);
    o.insert(QStringLiteral("role"),
             u.role == QStringLiteral("admin") ? QStringLiteral("admin") : QStringLiteral("user"));
    arr.append(o);
  }
  QSettings s(kOrg, kApp);
  s.setValue(QString::fromUtf8(kUsersKey), QJsonDocument(arr).toJson(QJsonDocument::Compact));
  s.remove(QString::fromUtf8(kLegacyKey));
  return true;
}

bool AuthStore::hasAnyUser() { return !loadUsers().isEmpty(); }

bool AuthStore::migrateLegacySinglePasswordIfNeeded() {
  QSettings s(kOrg, kApp);
  const QString legacy = s.value(QString::fromUtf8(kLegacyKey)).toString();
  if (legacy.isEmpty()) return false;
  const QByteArray raw = s.value(QString::fromUtf8(kUsersKey)).toByteArray();
  if (!raw.isEmpty()) {
    s.remove(QString::fromUtf8(kLegacyKey));
    return false;
  }
  AuthUser admin;
  admin.username = QStringLiteral("admin");
  admin.password_sha256 = legacy;
  admin.role = QStringLiteral("admin");
  QVector<AuthUser> users;
  users.push_back(admin);
  saveUsers(users);
  return true;
}

bool AuthStore::authenticate(const QString &username, const QString &plain, AuthUser *out) {
  const QString name = username.trimmed();
  const QString dig = hashPassword(plain);
  for (const AuthUser &u : loadUsers()) {
    if (u.username.compare(name, Qt::CaseInsensitive) == 0 && u.password_sha256 == dig) {
      if (out) *out = u;
      return true;
    }
  }
  return false;
}

bool AuthStore::upsertUser(const QString &username, const QString &plainPassword, const QString &role,
                           QString *error) {
  const QString name = username.trimmed();
  if (name.isEmpty()) {
    if (error) *error = QStringLiteral("用户名不能为空。");
    return false;
  }
  if (plainPassword.isEmpty()) {
    if (error) *error = QStringLiteral("密码不能为空。");
    return false;
  }
  QString r = role.trimmed().toLower();
  if (r != QStringLiteral("admin")) r = QStringLiteral("user");
  auto users = loadUsers();
  bool found = false;
  for (AuthUser &u : users) {
    if (u.username.compare(name, Qt::CaseInsensitive) == 0) {
      u.username = name;
      u.password_sha256 = hashPassword(plainPassword);
      u.role = r;
      found = true;
      break;
    }
  }
  if (!found) {
    AuthUser u;
    u.username = name;
    u.password_sha256 = hashPassword(plainPassword);
    u.role = r;
    users.push_back(u);
  }
  return saveUsers(users);
}

bool AuthStore::setPassword(const QString &username, const QString &plainPassword, QString *error) {
  if (plainPassword.isEmpty()) {
    if (error) *error = QStringLiteral("密码不能为空。");
    return false;
  }
  auto users = loadUsers();
  for (AuthUser &u : users) {
    if (u.username.compare(username.trimmed(), Qt::CaseInsensitive) == 0) {
      u.password_sha256 = hashPassword(plainPassword);
      return saveUsers(users);
    }
  }
  if (error) *error = QStringLiteral("用户不存在。");
  return false;
}

bool AuthStore::removeUser(const QString &username, QString *error) {
  auto users = loadUsers();
  const QString name = username.trimmed();
  AuthUser victim;
  bool found = false;
  QVector<AuthUser> kept;
  for (const AuthUser &u : users) {
    if (u.username.compare(name, Qt::CaseInsensitive) == 0) {
      victim = u;
      found = true;
      continue;
    }
    kept.push_back(u);
  }
  if (!found) {
    if (error) *error = QStringLiteral("用户不存在。");
    return false;
  }
  if (victim.role == QStringLiteral("admin")) {
    int admins = 0;
    for (const AuthUser &u : users)
      if (u.role == QStringLiteral("admin")) ++admins;
    if (admins <= 1) {
      if (error) *error = QStringLiteral("不能删除唯一的管理员。");
      return false;
    }
  }
  return saveUsers(kept);
}

bool AuthStore::setRole(const QString &username, const QString &role, QString *error) {
  QString r = role.trimmed().toLower();
  if (r != QStringLiteral("admin")) r = QStringLiteral("user");
  auto users = loadUsers();
  bool found = false;
  for (AuthUser &u : users) {
    if (u.username.compare(username.trimmed(), Qt::CaseInsensitive) == 0) {
      if (u.role == QStringLiteral("admin") && r != QStringLiteral("admin") && adminCount() <= 1) {
        if (error) *error = QStringLiteral("不能取消唯一管理员的身份。");
        return false;
      }
      u.role = r;
      found = true;
      break;
    }
  }
  if (!found) {
    if (error) *error = QStringLiteral("用户不存在。");
    return false;
  }
  return saveUsers(users);
}

int AuthStore::adminCount() {
  int n = 0;
  for (const AuthUser &u : loadUsers())
    if (u.role == QStringLiteral("admin")) ++n;
  return n;
}

QString AuthStore::currentUsername() { return g_user; }
QString AuthStore::currentRole() { return g_role; }
bool AuthStore::currentIsAdmin() { return g_role == QStringLiteral("admin"); }

void AuthStore::setCurrentSession(const AuthUser &u) {
  g_user = u.username;
  g_role = u.role;
  setLastLoginUsername(u.username);
}

void AuthStore::clearSession() {
  g_user.clear();
  g_role.clear();
}

QString AuthStore::lastLoginUsername() {
  QSettings s(kOrg, kApp);
  s.sync();
  QString u = s.value(QString::fromUtf8(kLastUserKey)).toString().trimmed();
  if (!u.isEmpty()) return u;
  // 回退：仅有一个账号时直接带出；多个则带出第一个管理员
  const auto users = loadUsers();
  if (users.size() == 1) return users.front().username;
  for (const AuthUser &x : users) {
    if (x.role == QStringLiteral("admin")) return x.username;
  }
  if (!users.isEmpty()) return users.front().username;
  return {};
}

void AuthStore::setLastLoginUsername(const QString &username) {
  QSettings s(kOrg, kApp);
  const QString u = username.trimmed();
  if (u.isEmpty())
    s.remove(QString::fromUtf8(kLastUserKey));
  else
    s.setValue(QString::fromUtf8(kLastUserKey), u);
  s.sync();
}

QString AuthStore::roleLabel(const QString &role) {
  return role == QStringLiteral("admin") ? QStringLiteral("管理员") : QStringLiteral("普通用户");
}
