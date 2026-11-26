#pragma once

#include <QString>
#include <QStringList>
#include <QVector>

/** Local multi-user accounts (QSettings). Passwords = SHA-256 hex; never leave the machine. */
struct AuthUser {
  QString username;
  QString password_sha256;
  QString role;  // "admin" | "user"
};

class AuthStore {
public:
  static QString hashPassword(const QString &plain);
  static QVector<AuthUser> loadUsers();
  static bool saveUsers(const QVector<AuthUser> &users);
  static bool hasAnyUser();
  static bool migrateLegacySinglePasswordIfNeeded();

  static bool authenticate(const QString &username, const QString &plain, AuthUser *out = nullptr);
  static bool upsertUser(const QString &username, const QString &plainPassword, const QString &role,
                         QString *error = nullptr);
  static bool setPassword(const QString &username, const QString &plainPassword, QString *error = nullptr);
  static bool removeUser(const QString &username, QString *error = nullptr);
  static bool setRole(const QString &username, const QString &role, QString *error = nullptr);
  static int adminCount();

  static QString currentUsername();
  static QString currentRole();
  static bool currentIsAdmin();
  static void setCurrentSession(const AuthUser &u);
  static void clearSession();

  /** Remember last successful login name (password never stored). */
  static QString lastLoginUsername();
  static void setLastLoginUsername(const QString &username);

  static QString roleLabel(const QString &role);
};
