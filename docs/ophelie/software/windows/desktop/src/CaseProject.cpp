#include "CaseProject.h"

#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <QMap>
#include <QtGlobal>

namespace {
QString joinUnder(const QString &root, const QString &rel) {
    if (rel.isEmpty())
        return {};
    if (QFileInfo(rel).isAbsolute())
        return QDir::cleanPath(rel);
    return QDir::cleanPath(root + "/" + rel);
}

QString withExe(const QString &path) {
    if (path.isEmpty())
        return path;
    if (path.endsWith(".exe", Qt::CaseInsensitive))
        return path;
    return path + ".exe";
}
} // namespace

QString CaseProject::binaryRelPathForKey(const QString &key) {
    // Keep in sync with linux_src/coldcrucible_solver/paths.py TARGETS.
    static const QMap<QString, QString> k = {
        {"val_cylinder",
         "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_analytic_cylinder_skin/bin/"
         "test_3d_ophelie_analytic_cylinder_skin"},
        {"val_dvd",
         "tests/extra_source_and_tests/2d_examples/test_2d_ophelie_natural_convection_validation/bin/"
         "test_2d_ophelie_natural_convection_validation"},
        {"val_zheng",
         "tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht/bin/"
         "test_2d_ophelie_zheng_fig12_cht"},
        {"val_order_viscous",
         "tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_viscous_spatial_order/bin/"
         "test_2d_ophelie_verify_interior_viscous_spatial_order"},
        {"val_order_heat",
         "tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_heat_spatial_order/bin/"
         "test_2d_ophelie_verify_interior_heat_spatial_order"},
        {"val_french_stir_relax",
         "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_stirring_glass_relax/bin/"
         "test_3d_ophelie_french_stirring_glass_relax"},
        {"val_french_stir",
         "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_stirring_em/bin/"
         "test_3d_ophelie_french_stirring_em"},
        {"val_team7",
         "tests/extra_source_and_tests/team7_aphi_ck/3d_examples/"
         "test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin/"
         "test_3d_aphi_ck_team7_native_geometry_bz_reference_probe"},
        {"val_fzg_relax",
         "tests/extra_source_and_tests/3d_examples/test_3d_fzg_typec_piv_relax/bin/"
         "test_3d_fzg_typec_piv_relax"},
        {"val_fzg",
         "tests/extra_source_and_tests/3d_examples/test_3d_fzg_typec_piv_ck/bin/"
         "test_3d_fzg_typec_piv_ck"},
    };
    return k.value(key);
}

std::optional<CaseProject> CaseProject::loadFromFile(const QString &caseJsonPath, const QString &defaultBuildRoot) {
    QFile f(caseJsonPath);
    if (!f.open(QIODevice::ReadOnly))
        return std::nullopt;
    const auto doc = QJsonDocument::fromJson(f.readAll());
    if (!doc.isObject())
        return std::nullopt;
    const auto o = doc.object();

    CaseProject c;
    c.path = caseJsonPath;
    c.raw = o;
    c.isValidation = o.value("case_kind").toString() == QLatin1String("validation") ||
                     o.value("schema_version").toString() == QLatin1String("ophelie-validation-2026-12-03");
    c.skipPrepare = o.value("skip_prepare").toBool(false);
    c.binaryKey = o.value("binary_key").toString();
    c.prepareBinaryKey = o.value("prepare_binary_key").toString();
    {
        const QString abs = QFileInfo(caseJsonPath).absolutePath().replace('\\', '/');
        const QString marker = QStringLiteral("/validation/");
        const int i = abs.lastIndexOf(marker);
        if (i >= 0)
            c.validationFolder = abs.mid(i + marker.size()).section('/', 0, 0);
    }

    c.displayName = o.value("project_name").toString();
    if (c.displayName.isEmpty())
        c.displayName = o.value("display_name").toString();
    if (c.displayName.isEmpty())
        c.displayName = o.value("title").toString();
    if (c.displayName.isEmpty())
        c.displayName = QFileInfo(caseJsonPath).dir().dirName();
    c.presetId = o.value("preset_id").toString(o.value("case_id").toString());
    c.stirringEnabled = o.value("stirring").toObject().value("enabled").toBool(false);
    c.mechanicsMode = o.value("mechanics_mode").toString(c.stirringEnabled ? "elastic_driven" : "none");

    const auto solver = o.value("solver").toObject();
    const QString hint = solver.value("build_root_hint").toString();
    const QString envRoot = qEnvironmentVariable("OPHELIE_BUILD_ROOT");
    if (!envRoot.isEmpty())
        c.buildRoot = QDir::cleanPath(envRoot);
    else if (!hint.isEmpty() && (QFileInfo(hint).isAbsolute() ? QDir(hint).exists() : true))
        c.buildRoot = QFileInfo(hint).isAbsolute() ? QDir::cleanPath(hint)
                                                   : joinUnder(defaultBuildRoot, hint);
    else
        c.buildRoot = defaultBuildRoot;
    if (c.buildRoot.isEmpty())
        c.buildRoot = defaultBuildRoot;

    if (c.isValidation) {
        const QString runRel = binaryRelPathForKey(c.binaryKey);
        const QString prepKey = c.prepareBinaryKey.isEmpty() ? QString() : c.prepareBinaryKey;
        const QString relaxRel = binaryRelPathForKey(prepKey);
        c.runExe = withExe(joinUnder(c.buildRoot, runRel));
        c.relaxExe = withExe(joinUnder(c.buildRoot, relaxRel));
        for (const auto &v : o.value("argv").toArray())
            c.runArgs << v.toString();
        // Expand {repo} placeholders loosely against build/runtime parent when present.
        for (QString &a : c.runArgs) {
            a.replace(QStringLiteral("{repo}"), c.buildRoot);
            a.replace(QStringLiteral("{reload_dir}"),
                      QDir(QFileInfo(c.relaxExe.isEmpty() ? c.runExe : c.relaxExe).absolutePath())
                          .filePath("reload"));
        }
        for (const auto &v : o.value("docs").toArray())
            c.warnings << v.toString();
        if (c.skipPrepare)
            c.warnings << QStringLiteral("专项算例：多数可直接开始计算（skip_prepare）。");
        return c;
    }

    c.relaxExe = withExe(joinUnder(c.buildRoot, solver.value("relax_exe_rel").toString()));
    c.runExe = withExe(joinUnder(c.buildRoot, solver.value("run_exe_rel").toString()));
    const QString heatedRel = solver.value("run_exe_heated_rel").toString();
    if (!heatedRel.isEmpty())
        c.runExeHeated = withExe(joinUnder(c.buildRoot, heatedRel));
    const QString rigidRel = solver.value("run_exe_rigid_rel").toString();
    if (!rigidRel.isEmpty())
        c.runExeRigid = withExe(joinUnder(c.buildRoot, rigidRel));
    // Fallback for older case.json without run_exe_rigid_rel.
    if (c.stirringEnabled && c.runExeRigid.isEmpty()) {
        c.runExeRigid = withExe(joinUnder(
            c.buildRoot,
            QStringLiteral(
                "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_rigid_heated/bin/"
                "test_3d_ophelie_client_stirring_rigid_heated")));
    }

    const auto geom = o.value("geometry").toObject();
    const QString dataRel = geom.value("data_dir_rel").toString();
    const QString underBuild = joinUnder(c.buildRoot, dataRel);
    if (!dataRel.isEmpty() && QDir(underBuild).exists()) {
        c.dataDir = underBuild;
    } else {
        const QString repoGuess = QFileInfo(caseJsonPath).absolutePath() + "/../../..";
        c.dataDir = joinUnder(QDir::cleanPath(repoGuess), dataRel);
        if (!QDir(c.dataDir).exists())
            c.dataDir = underBuild;
    }

    const auto smoke = solver.value("smoke").toObject();
    for (const auto &v : smoke.value("relax_args").toArray())
        c.relaxArgs << v.toString();
    for (const auto &v : smoke.value("run_args").toArray())
        c.runArgs << v.toString();
    for (const auto &v : o.value("labels").toObject().value("notes").toArray())
        c.warnings << v.toString();
    return c;
}

QString CaseProject::modeText() const {
    if (isValidation)
        return QStringLiteral("专项算例 / %1").arg(binaryKey.isEmpty() ? validationFolder : binaryKey);
    return stirringEnabled ? QString("机械搅拌 / %1").arg(mechanicsMode)
                           : QString("自然对流 / %1").arg(mechanicsMode);
}
