#pragma once

#include <QJsonObject>
#include <QString>
#include <QStringList>
#include <optional>

struct CaseProject {
    QString path;
    QString displayName;
    QString presetId;
    bool stirringEnabled = false;
    QString mechanicsMode = "none";
    QString buildRoot;
    QString relaxExe;
    QString runExe;         // elastic F0 (isothermal) or NC run
    QString runExeHeated;   // elastic F1 heated
    QString runExeRigid;    // prescribed rigid paddle + heat
    QString dataDir;
    QStringList relaxArgs;
    QStringList runArgs;
    QStringList warnings;
    QJsonObject raw;

    // Validation / 专项算例 (schema ophelie-validation-2026-12-03)
    bool isValidation = false;
    bool skipPrepare = false;
    QString binaryKey;
    QString prepareBinaryKey;
    QString validationFolder; // e.g. analytic_cylinder

    static std::optional<CaseProject> loadFromFile(const QString &caseJsonPath, const QString &defaultBuildRoot);
    QString modeText() const;

    /** binary_key → path relative to OPHELIE_BUILD / runtime root (without .exe). */
    static QString binaryRelPathForKey(const QString &key);
};
