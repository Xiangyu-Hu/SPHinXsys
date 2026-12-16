#include "ProjectModel.h"

#include <algorithm>
#include <cmath>

#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>

QJsonObject ProjectModel::ensureObject(const QString &key) const {
  return root_.value(key).toObject();
}

void ProjectModel::putObject(const QString &key, const QJsonObject &o) { root_.insert(key, o); }

bool ProjectModel::load(const QString &casePath, QString *error) {
  QFile f(casePath);
  if (!f.open(QIODevice::ReadOnly)) {
    if (error) *error = QStringLiteral("无法打开: %1").arg(casePath);
    return false;
  }
  const auto doc = QJsonDocument::fromJson(f.readAll());
  if (!doc.isObject()) {
    if (error) *error = QStringLiteral("case.json 不是对象");
    return false;
  }
  root_ = doc.object();
  case_path_ = casePath;
  project_dir_ = QFileInfo(casePath).absolutePath();
  const bool validation =
      root_.value(QStringLiteral("case_kind")).toString() == QStringLiteral("validation") ||
      root_.value(QStringLiteral("schema_version")).toString() == QStringLiteral("ophelie-validation-2026-12-03");
  // UI spin「坩埚内径」最小值曾是 50 mm；误存 0.05 m 后会反复触发离谱校验。
  // 甲方冷坩埚内径约 283 mm — 过小值视为损坏并自动纠正。
  if (!validation) {
    auto g = ensureObject(QStringLiteral("geometry"));
    const double d = g.value(QStringLiteral("crucible_inner_diameter_m")).toDouble(0.283);
    if (d < 0.15 || d > 0.6) {
      g.insert(QStringLiteral("crucible_inner_diameter_m"), 0.283);
      putObject(QStringLiteral("geometry"), g);
    }
  }
  return true;
}

bool ProjectModel::save(QString *error) const {
  if (case_path_.isEmpty()) {
    if (error) *error = QStringLiteral("无项目路径");
    return false;
  }
  QFile f(case_path_);
  if (!f.open(QIODevice::WriteOnly | QIODevice::Truncate)) {
    if (error) *error = QStringLiteral("无法写入: %1").arg(case_path_);
    return false;
  }
  f.write(QJsonDocument(root_).toJson(QJsonDocument::Indented));
  return true;
}

QString ProjectModel::projectName() const {
  return root_.value(QStringLiteral("project_name")).toString();
}
void ProjectModel::setProjectName(const QString &name) {
  root_.insert(QStringLiteral("project_name"), name.trimmed());
}

bool ProjectModel::stirringEnabled() const {
  return root_.value(QStringLiteral("stirring")).toObject().value(QStringLiteral("enabled")).toBool(false);
}

void ProjectModel::setStirringEnabled(bool on) {
  auto stirring = ensureObject(QStringLiteral("stirring"));
  stirring.insert(QStringLiteral("enabled"), on);
  if (!on) {
    stirring.insert(QStringLiteral("mechanics_mode"), QStringLiteral("none"));
    stirring.insert(QStringLiteral("paddle_mode"), QStringLiteral("none"));
  } else {
    // Doc248 product default: prescribed rigid paddle (elastic is opt-in).
    const QString cur = stirring.value(QStringLiteral("mechanics_mode")).toString();
    if (cur.isEmpty() || cur == QStringLiteral("none")) {
      stirring.insert(QStringLiteral("mechanics_mode"), QStringLiteral("prescribed_rigid_rotation"));
      stirring.insert(QStringLiteral("paddle_mode"), QStringLiteral("rigid"));
    }
  }
  putObject(QStringLiteral("stirring"), stirring);
}

QString ProjectModel::mechanicsMode() const {
  return ensureObject(QStringLiteral("stirring")).value(QStringLiteral("mechanics_mode")).toString(QStringLiteral("none"));
}

void ProjectModel::setMechanicsMode(const QString &mode) {
  auto stirring = ensureObject(QStringLiteral("stirring"));
  const QString m = mode.trimmed();
  stirring.insert(QStringLiteral("mechanics_mode"), m);
  const bool rigid = (m == QStringLiteral("prescribed_rigid_rotation") || m == QStringLiteral("prescribed_rigid") ||
                      m == QStringLiteral("rigid") || m == QStringLiteral("rigid_driven"));
  stirring.insert(QStringLiteral("paddle_mode"),
                  rigid ? QStringLiteral("rigid")
                        : (m == QStringLiteral("elastic_driven") ? QStringLiteral("elastic") : QStringLiteral("none")));
  putObject(QStringLiteral("stirring"), stirring);
}

bool ProjectModel::paddleIsRigid() const {
  const QString m = mechanicsMode();
  if (m == QStringLiteral("elastic_driven")) return false;
  if (m == QStringLiteral("prescribed_rigid_rotation") || m == QStringLiteral("prescribed_rigid") ||
      m == QStringLiteral("rigid") || m == QStringLiteral("rigid_driven"))
    return true;
  const QString pm =
      ensureObject(QStringLiteral("stirring")).value(QStringLiteral("paddle_mode")).toString(QStringLiteral("rigid"));
  return pm != QStringLiteral("elastic");
}

double ProjectModel::meltHeightM() const {
  return ensureObject(QStringLiteral("geometry")).value(QStringLiteral("melt_height_m")).toDouble(0.23);
}
void ProjectModel::setMeltHeightM(double v) {
  auto g = ensureObject(QStringLiteral("geometry"));
  g.insert(QStringLiteral("melt_height_m"), v);
  putObject(QStringLiteral("geometry"), g);
}

double ProjectModel::tInitialK() const {
  return ensureObject(QStringLiteral("thermal")).value(QStringLiteral("t_initial_k")).toDouble(1273.15);
}
void ProjectModel::setTInitialK(double v) {
  auto t = ensureObject(QStringLiteral("thermal"));
  t.insert(QStringLiteral("t_initial_k"), v);
  putObject(QStringLiteral("thermal"), t);
}

QString ProjectModel::thermalBoundaryMode() const {
  return ensureObject(QStringLiteral("thermal"))
      .value(QStringLiteral("boundary_mode"))
      .toString(QStringLiteral("french_natural"));
}
void ProjectModel::setThermalBoundaryMode(const QString &mode) {
  auto t = ensureObject(QStringLiteral("thermal"));
  t.insert(QStringLiteral("boundary_mode"), mode);
  putObject(QStringLiteral("thermal"), t);
}
double ProjectModel::thermalHSide() const {
  return ensureObject(QStringLiteral("thermal")).value(QStringLiteral("h_side_W_m2K")).toDouble(70.0);
}
void ProjectModel::setThermalHSide(double v) {
  auto t = ensureObject(QStringLiteral("thermal"));
  t.insert(QStringLiteral("h_side_W_m2K"), v);
  putObject(QStringLiteral("thermal"), t);
}
double ProjectModel::thermalHBottom() const {
  return ensureObject(QStringLiteral("thermal")).value(QStringLiteral("h_bottom_W_m2K")).toDouble(35.0);
}
void ProjectModel::setThermalHBottom(double v) {
  auto t = ensureObject(QStringLiteral("thermal"));
  t.insert(QStringLiteral("h_bottom_W_m2K"), v);
  putObject(QStringLiteral("thermal"), t);
}
double ProjectModel::thermalHFree() const {
  return ensureObject(QStringLiteral("thermal")).value(QStringLiteral("h_free_W_m2K")).toDouble(10.0);
}
void ProjectModel::setThermalHFree(double v) {
  auto t = ensureObject(QStringLiteral("thermal"));
  t.insert(QStringLiteral("h_free_W_m2K"), v);
  putObject(QStringLiteral("thermal"), t);
}
double ProjectModel::thermalEmissivity() const {
  return ensureObject(QStringLiteral("thermal")).value(QStringLiteral("emissivity")).toDouble(0.4);
}
void ProjectModel::setThermalEmissivity(double v) {
  auto t = ensureObject(QStringLiteral("thermal"));
  t.insert(QStringLiteral("emissivity"), v);
  putObject(QStringLiteral("thermal"), t);
}
double ProjectModel::thermalTCoolK() const {
  return ensureObject(QStringLiteral("thermal")).value(QStringLiteral("t_cool_K")).toDouble(300.0);
}
void ProjectModel::setThermalTCoolK(double v) {
  auto t = ensureObject(QStringLiteral("thermal"));
  t.insert(QStringLiteral("t_cool_K"), v);
  putObject(QStringLiteral("thermal"), t);
}

QString ProjectModel::heatingMode() const {
  return ensureObject(QStringLiteral("heating")).value(QStringLiteral("mode")).toString(QStringLiteral("none"));
}
void ProjectModel::setHeatingMode(const QString &mode) {
  auto h = ensureObject(QStringLiteral("heating"));
  h.insert(QStringLiteral("mode"), mode);
  if (mode == QStringLiteral("fixed_absorbed_power") || mode == QStringLiteral("spatial_frozen_q"))
    h.insert(QStringLiteral("em_control"), QStringLiteral("fixed-power"));
  putObject(QStringLiteral("heating"), h);
}

double ProjectModel::meltAbsorbedPowerW() const {
  const auto h = ensureObject(QStringLiteral("heating"));
  // Doc248: prefer target absorbed / heat-power; fall back to legacy melt_absorbed.
  if (h.contains(QStringLiteral("target_absorbed_power_W")))
    return h.value(QStringLiteral("target_absorbed_power_W")).toDouble(18000.0);
  if (h.contains(QStringLiteral("heat_power_W")))
    return h.value(QStringLiteral("heat_power_W")).toDouble(15000.0);
  if (h.contains(QStringLiteral("melt_absorbed_power_W")))
    return h.value(QStringLiteral("melt_absorbed_power_W")).toDouble(15000.0);
  return h.value(QStringLiteral("generator_input_power_W")).toDouble(30000.0);
}
void ProjectModel::setMeltAbsorbedPowerW(double v) {
  auto h = ensureObject(QStringLiteral("heating"));
  h.insert(QStringLiteral("melt_absorbed_power_W"), v);
  h.insert(QStringLiteral("target_absorbed_power_W"), v);
  h.insert(QStringLiteral("heat_power_W"), v);
  putObject(QStringLiteral("heating"), h);
}

double ProjectModel::dpM() const {
  const auto n = ensureObject(QStringLiteral("numerics"));
  if (n.contains(QStringLiteral("dp_m"))) return n.value(QStringLiteral("dp_m")).toDouble(0.01);
  // Doc248 C0 NC stores dp under geometry.
  return ensureObject(QStringLiteral("geometry")).value(QStringLiteral("dp_m")).toDouble(0.01);
}
void ProjectModel::setDpM(double v) {
  auto n = ensureObject(QStringLiteral("numerics"));
  n.insert(QStringLiteral("dp_m"), v);
  putObject(QStringLiteral("numerics"), n);
}

double ProjectModel::endTimeS() const {
  // Product defaults: 10 s (not 0.05). Tiny defaults caused “瞬间算完、无输出” when case lacked end_time_s.
  return ensureObject(QStringLiteral("run")).value(QStringLiteral("end_time_s")).toDouble(10.0);
}
void ProjectModel::setEndTimeS(double v) {
  auto r = ensureObject(QStringLiteral("run"));
  r.insert(QStringLiteral("end_time_s"), v);
  putObject(QStringLiteral("run"), r);
}

double ProjectModel::outputIntervalS() const {
  return ensureObject(QStringLiteral("run")).value(QStringLiteral("output_interval_s")).toDouble(1.0);
}
void ProjectModel::setOutputIntervalS(double v) {
  auto r = ensureObject(QStringLiteral("run"));
  r.insert(QStringLiteral("output_interval_s"), v);
  putObject(QStringLiteral("run"), r);
}

QString ProjectModel::backend() const {
  return ensureObject(QStringLiteral("run")).value(QStringLiteral("backend")).toString(QStringLiteral("nvidia_sycl_gpu"));
}
void ProjectModel::setBackend(const QString &name) {
  auto r = ensureObject(QStringLiteral("run"));
  r.insert(QStringLiteral("backend"), name);
  putObject(QStringLiteral("run"), r);
}

double ProjectModel::rpm() const {
  return ensureObject(QStringLiteral("stirring")).value(QStringLiteral("rpm")).toDouble(10.0);
}
void ProjectModel::setRpm(double v) {
  auto s = ensureObject(QStringLiteral("stirring"));
  s.insert(QStringLiteral("rpm"), v);
  putObject(QStringLiteral("stirring"), s);
}

double ProjectModel::sigma() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("sigma_S_per_m_at_ref")).toDouble(16.0);
}
void ProjectModel::setSigma(double v) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("sigma_S_per_m_at_ref"), v);
  putObject(QStringLiteral("material"), m);
}

double ProjectModel::mu() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("mu_Pa_s_at_ref")).toDouble(14.532);
}
void ProjectModel::setMu(double v) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("mu_Pa_s_at_ref"), v);
  putObject(QStringLiteral("material"), m);
}

QString ProjectModel::sigmaModel() const {
  return ensureObject(QStringLiteral("material"))
      .value(QStringLiteral("sigma_model"))
      .toString(QStringLiteral("constant"));
}
void ProjectModel::setSigmaModel(const QString &mode) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("sigma_model"), mode);
  putObject(QStringLiteral("material"), m);
}
QString ProjectModel::sigmaFormula() const {
  return ensureObject(QStringLiteral("material"))
      .value(QStringLiteral("sigma_formula"))
      .toString(QStringLiteral("16"));
}
void ProjectModel::setSigmaFormula(const QString &f) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("sigma_formula"), f);
  putObject(QStringLiteral("material"), m);
}
QString ProjectModel::sigmaCsv() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("sigma_csv")).toString();
}
void ProjectModel::setSigmaCsv(const QString &relOrAbs) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("sigma_csv"), relOrAbs);
  putObject(QStringLiteral("material"), m);
}
QString ProjectModel::muModel() const {
  const auto m = ensureObject(QStringLiteral("material"));
  if (m.contains(QStringLiteral("mu_model"))) return m.value(QStringLiteral("mu_model")).toString();
  return m.value(QStringLiteral("mu_preset")).toString(QStringLiteral("constant"));
}
void ProjectModel::setMuModel(const QString &mode) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("mu_model"), mode);
  m.insert(QStringLiteral("mu_preset"), mode);  // keep legacy key in sync
  putObject(QStringLiteral("material"), m);
}
QString ProjectModel::muFormula() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("mu_formula")).toString(QStringLiteral("14.532"));
}
void ProjectModel::setMuFormula(const QString &f) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("mu_formula"), f);
  putObject(QStringLiteral("material"), m);
}
QString ProjectModel::muCsv() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("mu_csv")).toString();
}
void ProjectModel::setMuCsv(const QString &relOrAbs) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("mu_csv"), relOrAbs);
  putObject(QStringLiteral("material"), m);
}

double ProjectModel::rho() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("rho_kg_m3")).toDouble(2700.0);
}
void ProjectModel::setRho(double v) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("rho_kg_m3"), v);
  putObject(QStringLiteral("material"), m);
}

double ProjectModel::cp() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("cp_J_kgK")).toDouble(1150.0);
}
void ProjectModel::setCp(double v) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("cp_J_kgK"), v);
  putObject(QStringLiteral("material"), m);
}

double ProjectModel::conductivity() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("k_W_mK")).toDouble(4.0);
}
void ProjectModel::setConductivity(double v) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("k_W_mK"), v);
  putObject(QStringLiteral("material"), m);
}

double ProjectModel::beta() const {
  return ensureObject(QStringLiteral("material")).value(QStringLiteral("beta_1_K")).toDouble(1e-5);
}
void ProjectModel::setBeta(double v) {
  auto m = ensureObject(QStringLiteral("material"));
  m.insert(QStringLiteral("beta_1_K"), v);
  putObject(QStringLiteral("material"), m);
}

QString ProjectModel::buoyancyModel() const {
  const QString m =
      ensureObject(QStringLiteral("material")).value(QStringLiteral("buoyancy_model")).toString(QStringLiteral("boussinesq"));
  return m.isEmpty() ? QStringLiteral("boussinesq") : m;
}
void ProjectModel::setBuoyancyModel(const QString &m) {
  auto mat = ensureObject(QStringLiteral("material"));
  mat.insert(QStringLiteral("buoyancy_model"), m);
  putObject(QStringLiteral("material"), mat);
}

QString ProjectModel::paddleConstitutive() const {
  const QString m = ensureObject(QStringLiteral("stirring"))
                        .value(QStringLiteral("paddle_constitutive"))
                        .toString(QStringLiteral("neo_hookean"));
  return m.isEmpty() ? QStringLiteral("neo_hookean") : m;
}
void ProjectModel::setPaddleConstitutive(const QString &m) {
  auto s = ensureObject(QStringLiteral("stirring"));
  s.insert(QStringLiteral("paddle_constitutive"), m);
  putObject(QStringLiteral("stirring"), s);
}

double ProjectModel::paddleYoungsModulusPa() const {
  const auto mat = ensureObject(QStringLiteral("material"));
  if (mat.contains(QStringLiteral("paddle_youngs_modulus_Pa")))
    return mat.value(QStringLiteral("paddle_youngs_modulus_Pa")).toDouble(2.0e8);
  if (mat.contains(QStringLiteral("paddle_youngs_modulus_pa")))
    return mat.value(QStringLiteral("paddle_youngs_modulus_pa")).toDouble(2.0e8);
  return 2.0e8;  // Doc248 ASSUMED soft E default for elastic demo
}
void ProjectModel::setPaddleYoungsModulusPa(double v) {
  auto mat = ensureObject(QStringLiteral("material"));
  mat.insert(QStringLiteral("paddle_youngs_modulus_Pa"), v);
  mat.insert(QStringLiteral("paddle_youngs_modulus_status"),
             QStringLiteral("ASSUMED_soft_E_NOT_stainless_certificate"));
  putObject(QStringLiteral("material"), mat);
}

double ProjectModel::frequencyHz() const {
  const auto h = ensureObject(QStringLiteral("heating"));
  if (h.contains(QStringLiteral("frequency_Hz"))) return h.value(QStringLiteral("frequency_Hz")).toDouble(1e5);
  return root_.value(QStringLiteral("frequency_hz")).toDouble(1e5);
}
void ProjectModel::setFrequencyHz(double v) {
  auto h = ensureObject(QStringLiteral("heating"));
  h.insert(QStringLiteral("frequency_Hz"), v);
  putObject(QStringLiteral("heating"), h);
}

double ProjectModel::coilCurrentA() const {
  return ensureObject(QStringLiteral("heating")).value(QStringLiteral("coil_current_A")).toDouble(0.0);
}
void ProjectModel::setCoilCurrentA(double v) {
  auto h = ensureObject(QStringLiteral("heating"));
  h.insert(QStringLiteral("coil_current_A"), v);
  putObject(QStringLiteral("heating"), h);
}

double ProjectModel::paddleLowestHeightM() const {
  return ensureObject(QStringLiteral("stirring")).value(QStringLiteral("paddle_lowest_height_m")).toDouble(0.180);
}
void ProjectModel::setPaddleLowestHeightM(double v) {
  auto s = ensureObject(QStringLiteral("stirring"));
  s.insert(QStringLiteral("paddle_lowest_height_m"), v);
  putObject(QStringLiteral("stirring"), s);
}

double ProjectModel::omegaRampS() const {
  return ensureObject(QStringLiteral("stirring")).value(QStringLiteral("omega_ramp_s")).toDouble(0.05);
}
void ProjectModel::setOmegaRampS(double v) {
  auto s = ensureObject(QStringLiteral("stirring"));
  s.insert(QStringLiteral("omega_ramp_s"), v);
  putObject(QStringLiteral("stirring"), s);
}

double ProjectModel::clampTopBandM() const {
  return ensureObject(QStringLiteral("stirring")).value(QStringLiteral("clamp_top_band_m")).toDouble(0.05);
}
void ProjectModel::setClampTopBandM(double v) {
  auto s = ensureObject(QStringLiteral("stirring"));
  s.insert(QStringLiteral("clamp_top_band_m"), v);
  putObject(QStringLiteral("stirring"), s);
}

double ProjectModel::crucibleInnerDiameterM() const {
  return ensureObject(QStringLiteral("geometry")).value(QStringLiteral("crucible_inner_diameter_m")).toDouble(0.283);
}
void ProjectModel::setCrucibleInnerDiameterM(double v) {
  // Reject the historical 50 mm spin-floor artifact (0.05 m) and other nonsense.
  if (v < 0.15 || v > 0.6) v = 0.283;
  auto g = ensureObject(QStringLiteral("geometry"));
  g.insert(QStringLiteral("crucible_inner_diameter_m"), v);
  putObject(QStringLiteral("geometry"), g);
}

QString ProjectModel::crucibleGeomMode() const {
  return ensureObject(QStringLiteral("geometry")).value(QStringLiteral("crucible_mode")).toString(QStringLiteral("import_stl"));
}
void ProjectModel::setCrucibleGeomMode(const QString &mode) {
  auto g = ensureObject(QStringLiteral("geometry"));
  g.insert(QStringLiteral("crucible_mode"), mode);
  putObject(QStringLiteral("geometry"), g);
}

static QJsonObject offsetObj(const QJsonObject &g, const QString &key) {
  return g.value(key).toObject();
}

bool ProjectModel::autoPlaceThermocouple() const {
  return ensureObject(QStringLiteral("geometry")).value(QStringLiteral("auto_place_thermocouple")).toBool(true);
}
void ProjectModel::setAutoPlaceThermocouple(bool on) {
  auto g = ensureObject(QStringLiteral("geometry"));
  g.insert(QStringLiteral("auto_place_thermocouple"), on);
  putObject(QStringLiteral("geometry"), g);
}
double ProjectModel::thermocoupleOffsetXM() const {
  return offsetObj(ensureObject(QStringLiteral("geometry")), QStringLiteral("thermocouple_offset_m"))
      .value(QStringLiteral("x"))
      .toDouble(0.0);
}
double ProjectModel::thermocoupleOffsetYM() const {
  return offsetObj(ensureObject(QStringLiteral("geometry")), QStringLiteral("thermocouple_offset_m"))
      .value(QStringLiteral("y"))
      .toDouble(0.0);
}
double ProjectModel::thermocoupleOffsetZM() const {
  return offsetObj(ensureObject(QStringLiteral("geometry")), QStringLiteral("thermocouple_offset_m"))
      .value(QStringLiteral("z"))
      .toDouble(0.0);
}
void ProjectModel::setThermocoupleOffsetM(double x, double y, double z) {
  auto g = ensureObject(QStringLiteral("geometry"));
  QJsonObject o;
  o.insert(QStringLiteral("x"), x);
  o.insert(QStringLiteral("y"), y);
  o.insert(QStringLiteral("z"), z);
  g.insert(QStringLiteral("thermocouple_offset_m"), o);
  putObject(QStringLiteral("geometry"), g);
}
double ProjectModel::paddleOffsetXM() const {
  return offsetObj(ensureObject(QStringLiteral("geometry")), QStringLiteral("paddle_offset_m"))
      .value(QStringLiteral("x"))
      .toDouble(0.0);
}
double ProjectModel::paddleOffsetYM() const {
  return offsetObj(ensureObject(QStringLiteral("geometry")), QStringLiteral("paddle_offset_m"))
      .value(QStringLiteral("y"))
      .toDouble(0.0);
}
double ProjectModel::paddleOffsetZM() const {
  return offsetObj(ensureObject(QStringLiteral("geometry")), QStringLiteral("paddle_offset_m"))
      .value(QStringLiteral("z"))
      .toDouble(0.0);
}
void ProjectModel::setPaddleOffsetM(double x, double y, double z) {
  auto g = ensureObject(QStringLiteral("geometry"));
  QJsonObject o;
  o.insert(QStringLiteral("x"), x);
  o.insert(QStringLiteral("y"), y);
  o.insert(QStringLiteral("z"), z);
  g.insert(QStringLiteral("paddle_offset_m"), o);
  putObject(QStringLiteral("geometry"), g);
}

double ProjectModel::thermocoupleImmersionM() const {
  return ensureObject(QStringLiteral("geometry"))
      .value(QStringLiteral("thermocouple_immersion_m"))
      .toDouble(0.12);
}
void ProjectModel::setThermocoupleImmersionM(double v) {
  auto g = ensureObject(QStringLiteral("geometry"));
  g.insert(QStringLiteral("thermocouple_immersion_m"), v);
  putObject(QStringLiteral("geometry"), g);
}

void ProjectModel::applyDefaultThermocouplePlacement() {
  if (!autoPlaceThermocouple()) return;
  // 热电偶底部（测点）默认在液面以下 immersion（12 cm）：tip_z = melt_height - immersion
  const double immerse = thermocoupleImmersionM() > 0 ? thermocoupleImmersionM() : 0.12;
  const double tip_z = std::max(0.01, meltHeightM() - immerse);
  if (!stirringEnabled()) {
    setThermocoupleOffsetM(0.0, 0.0, tip_z);
  } else {
    // 与桨共面（默认 x–z：y=0），径向取中心到内壁中点
    const double r_mid = 0.5 * crucibleInnerDiameterM() * 0.5;
    setThermocoupleOffsetM(r_mid, 0.0, tip_z);
  }
}

void ProjectModel::applyDefaultPaddlePlacement() {
  if (!stirringEnabled()) return;
  const double ax = paddleOffsetXM();
  const double ay = paddleOffsetYM();
  if (std::fabs(ax) + std::fabs(ay) > 1e-9) return;
  // 甲方搅拌装配历史偏心约 −67 mm（X）；CAD 居中后用 offset 恢复偏心轴
  setPaddleOffsetM(-0.067, 0.0, paddleOffsetZM());
}

int ProjectModel::relaxSteps() const {
  return ensureObject(QStringLiteral("numerics")).value(QStringLiteral("relax_steps")).toInt(20);
}
void ProjectModel::setRelaxSteps(int v) {
  auto n = ensureObject(QStringLiteral("numerics"));
  n.insert(QStringLiteral("relax_steps"), v);
  putObject(QStringLiteral("numerics"), n);
}

int ProjectModel::vtpEvery() const {
  return ensureObject(QStringLiteral("numerics")).value(QStringLiteral("relax_vtp_every")).toInt(20);
}
void ProjectModel::setVtpEvery(int v) {
  auto n = ensureObject(QStringLiteral("numerics"));
  n.insert(QStringLiteral("relax_vtp_every"), v);
  putObject(QStringLiteral("numerics"), n);
}

double ProjectModel::hydroSettleS() const {
  const double v = ensureObject(QStringLiteral("run")).value(QStringLiteral("hydro_settle_s")).toDouble(0.05);
  return v > 0 ? v : 0.05;  // 0 in legacy case → client default ceiling
}
void ProjectModel::setHydroSettleS(double v) {
  auto r = ensureObject(QStringLiteral("run"));
  r.insert(QStringLiteral("hydro_settle_s"), v);
  putObject(QStringLiteral("run"), r);
}

double ProjectModel::hydroSettleUQuiet() const {
  return ensureObject(QStringLiteral("run")).value(QStringLiteral("hydro_settle_u_quiet")).toDouble(5.0e-3);
}
void ProjectModel::setHydroSettleUQuiet(double v) {
  auto r = ensureObject(QStringLiteral("run"));
  r.insert(QStringLiteral("hydro_settle_u_quiet"), v);
  putObject(QStringLiteral("run"), r);
}

int ProjectModel::hydroSettleQuietSteps() const {
  return ensureObject(QStringLiteral("run")).value(QStringLiteral("hydro_settle_quiet_steps")).toInt(20);
}
void ProjectModel::setHydroSettleQuietSteps(int v) {
  auto r = ensureObject(QStringLiteral("run"));
  r.insert(QStringLiteral("hydro_settle_quiet_steps"), v);
  putObject(QStringLiteral("run"), r);
}

double ProjectModel::hydroSettleMinTimeS() const {
  return ensureObject(QStringLiteral("run")).value(QStringLiteral("hydro_settle_min_time")).toDouble(0.01);
}
void ProjectModel::setHydroSettleMinTimeS(double v) {
  auto r = ensureObject(QStringLiteral("run"));
  r.insert(QStringLiteral("hydro_settle_min_time"), v);
  putObject(QStringLiteral("run"), r);
}

double ProjectModel::displayDpCoilM() const {
  const auto n = ensureObject(QStringLiteral("numerics"));
  if (n.contains(QStringLiteral("display_dp_coil_m")))
    return n.value(QStringLiteral("display_dp_coil_m")).toDouble(0.0015);
  return std::max(0.0008, 0.35 * dpM());
}
void ProjectModel::setDisplayDpCoilM(double v) {
  auto n = ensureObject(QStringLiteral("numerics"));
  n.insert(QStringLiteral("display_dp_coil_m"), v);
  putObject(QStringLiteral("numerics"), n);
}

double ProjectModel::displayDpCoolingM() const {
  const auto n = ensureObject(QStringLiteral("numerics"));
  if (n.contains(QStringLiteral("display_dp_cooling_m")))
    return n.value(QStringLiteral("display_dp_cooling_m")).toDouble(0.0015);
  return std::max(0.0008, 0.35 * dpM());
}
void ProjectModel::setDisplayDpCoolingM(double v) {
  auto n = ensureObject(QStringLiteral("numerics"));
  n.insert(QStringLiteral("display_dp_cooling_m"), v);
  putObject(QStringLiteral("numerics"), n);
}

QString ProjectModel::roleStl(const QString &role) const {
  const auto rel = roleStlRelative(role);
  if (rel.isEmpty()) return {};
  const QFileInfo fi(rel);
  if (fi.isAbsolute()) return fi.absoluteFilePath();
  return QFileInfo(project_dir_ + QLatin1Char('/') + rel).absoluteFilePath();
}

QString ProjectModel::roleStlRelative(const QString &role) const {
  return ensureObject(QStringLiteral("assembly"))
      .value(QStringLiteral("roles"))
      .toObject()
      .value(role)
      .toString();
}

bool ProjectModel::setRoleStl(const QString &role, const QString &absoluteOrRelativePath, QString *error) {
  if (project_dir_.isEmpty()) {
    if (error) *error = QStringLiteral("请先打开或保存项目");
    return false;
  }
  QFileInfo src(absoluteOrRelativePath);
  if (!src.exists() || !src.isFile()) {
    if (error) *error = QStringLiteral("STL 不存在: %1").arg(absoluteOrRelativePath);
    return false;
  }
  const QString assets = project_dir_ + QStringLiteral("/assets");
  QDir().mkpath(assets);
  const QString dest = assets + QLatin1Char('/') + src.fileName();
  if (QFileInfo(dest).absoluteFilePath() != src.absoluteFilePath()) {
    QFile::remove(dest);
    if (!QFile::copy(src.absoluteFilePath(), dest)) {
      if (error) *error = QStringLiteral("无法复制到项目 assets/: %1").arg(dest);
      return false;
    }
  }
  auto assembly = ensureObject(QStringLiteral("assembly"));
  auto roles = assembly.value(QStringLiteral("roles")).toObject();
  roles.insert(role, QStringLiteral("assets/") + src.fileName());
  assembly.insert(QStringLiteral("roles"), roles);
  putObject(QStringLiteral("assembly"), assembly);
  return true;
}

QStringList ProjectModel::assemblyRoles() const {
  return ensureObject(QStringLiteral("assembly")).value(QStringLiteral("roles")).toObject().keys();
}

QString ProjectModel::resultsRoot() const {
  return ensureObject(QStringLiteral("paths")).value(QStringLiteral("results_root")).toString();
}
void ProjectModel::setResultsRoot(const QString &absolutePath) {
  auto paths = ensureObject(QStringLiteral("paths"));
  if (absolutePath.trimmed().isEmpty()) paths.remove(QStringLiteral("results_root"));
  else paths.insert(QStringLiteral("results_root"), absolutePath.trimmed());
  if (paths.isEmpty()) root_.remove(QStringLiteral("paths"));
  else putObject(QStringLiteral("paths"), paths);
}

QString ProjectModel::purpose() const { return root_.value(QStringLiteral("purpose")).toString(); }

QString ProjectModel::paramTitle() const {
  const bool validation =
      root_.value(QStringLiteral("case_kind")).toString() == QStringLiteral("validation") ||
      root_.value(QStringLiteral("schema_version")).toString() == QStringLiteral("ophelie-validation-2026-12-03");
  if (validation) {
    const QString name = projectName().trimmed();
    const QString key = root_.value(QStringLiteral("binary_key")).toString();
    const QString cid = root_.value(QStringLiteral("case_id")).toString();
    const bool french =
        key == QStringLiteral("val_french_stir") || cid.contains(QStringLiteral("french")) ||
        cid.contains(QStringLiteral("stirring_em"));
    if (french) {
      return name.isEmpty() ? QStringLiteral("仿真参数 — 冷坩埚搅拌 EM（可改）")
                            : QStringLiteral("仿真参数 — %1（可改）").arg(name);
    }
    return name.isEmpty() ? QStringLiteral("仿真参数（只读）") : QStringLiteral("仿真参数 — %1（只读）").arg(name);
  }
  if (stirringEnabled()) {
    return paddleIsRigid() ? QStringLiteral("仿真参数 — 机械搅拌（刚体桨）")
                           : QStringLiteral("仿真参数 — 机械搅拌（弹性桨）");
  }
  return QStringLiteral("仿真参数 — 自然对流");
}

QString ProjectModel::acceptanceSummary() const {
  QStringList lines;
  lines << QStringLiteral("项目名: %1").arg(projectName());
  const bool validation =
      root_.value(QStringLiteral("case_kind")).toString() == QStringLiteral("validation") ||
      root_.value(QStringLiteral("schema_version")).toString() == QStringLiteral("ophelie-validation-2026-12-03");
  if (validation) {
    const QString key = root_.value(QStringLiteral("binary_key")).toString();
    const QString cid = root_.value(QStringLiteral("case_id")).toString();
    const bool french =
        key == QStringLiteral("val_french_stir") || cid.contains(QStringLiteral("french")) ||
        cid.contains(QStringLiteral("stirring_em"));
    if (french) {
      lines << QStringLiteral("模式: 冷坩埚搅拌 EM（参数可改；专用二进制）");
    } else {
      lines << QStringLiteral("模式: 专项验证（出厂参数已锁定，一键开始计算）");
    }
    lines << QStringLiteral("binary_key: %1").arg(key);
    const auto argv = root_.value(QStringLiteral("argv")).toArray();
    if (!argv.isEmpty()) {
      QStringList av;
      for (const auto &v : argv) av << v.toString();
      lines << QStringLiteral("%1 argv: %2")
                   .arg(french ? QStringLiteral("当前") : QStringLiteral("冻结"), av.join(QLatin1Char(' ')));
    }
    if (french) {
      const auto run = root_.value(QStringLiteral("run")).toObject();
      lines << QStringLiteral("结束时间: %1 s（可改，同正式算例）")
                   .arg(run.value(QStringLiteral("end_time_s")).toDouble(endTimeS()));
      lines << QStringLiteral("后处理帧间隔: %1 s（可改）")
                   .arg(run.value(QStringLiteral("output_interval_s")).toDouble(outputIntervalS()));
    }
    const auto phys = root_.value(QStringLiteral("locked_physics")).toObject();
    if (!phys.isEmpty()) {
      if (phys.contains(QStringLiteral("n")))
        lines << QStringLiteral("分辨率 n: %1").arg(phys.value(QStringLiteral("n")).toInt());
      if (!french && phys.contains(QStringLiteral("end_time_s")))
        lines << QStringLiteral("结束时间: %1 s").arg(phys.value(QStringLiteral("end_time_s")).toDouble());
      if (phys.contains(QStringLiteral("target_absorbed_power_W")))
        lines << QStringLiteral("吸收功率: %1 kW")
                     .arg(phys.value(QStringLiteral("target_absorbed_power_W")).toDouble() / 1000.0);
      if (phys.contains(QStringLiteral("frequency_Hz")))
        lines << QStringLiteral("频率: %1 Hz").arg(phys.value(QStringLiteral("frequency_Hz")).toDouble());
      if (phys.contains(QStringLiteral("rotation_rpm")))
        lines << QStringLiteral("转速: %1 rpm").arg(phys.value(QStringLiteral("rotation_rpm")).toDouble());
      if (phys.contains(QStringLiteral("h_side")))
        lines << QStringLiteral("h_side/bottom/free: %1 / %2 / %3")
                     .arg(phys.value(QStringLiteral("h_side")).toDouble())
                     .arg(phys.value(QStringLiteral("h_bottom")).toDouble())
                     .arg(phys.value(QStringLiteral("h_free")).toDouble());
      if (phys.contains(QStringLiteral("mu")))
        lines << QStringLiteral("μ=%1  kf=%2  ks=%3")
                     .arg(phys.value(QStringLiteral("mu")).toDouble())
                     .arg(phys.value(QStringLiteral("kf")).toDouble())
                     .arg(phys.value(QStringLiteral("ks")).toDouble());
    }
    if (french) {
      lines << QStringLiteral("说明: 出厂 Qmax 为 oneshot EM（thermo-em-coupling=off）；"
                              "模拟时长等运行参数与正式算例一样可改，开始计算时写入 argv。"
                              "验收门控仍按文献 Qmax；改参后勿默认宣称出厂 ≤7%。");
    } else {
      lines << QStringLiteral("说明: 勿改自然对流/搅拌产品页参数；本算例直跑专用二进制。");
    }
    return lines.join(QLatin1Char('\n'));
  }
  lines << QStringLiteral("模式: %1").arg(stirringEnabled() ? QStringLiteral("机械搅拌") : QStringLiteral("自然对流"));
  if (stirringEnabled()) {
    lines << QStringLiteral("桨模式: %1").arg(paddleIsRigid() ? QStringLiteral("刚体（默认）") : QStringLiteral("弹性（高级）"));
    lines << QStringLiteral("力学: %1").arg(mechanicsMode());
    lines << QStringLiteral("桨偏心: X=%1 mm, Y=%2 mm")
                 .arg(paddleOffsetXM() * 1000.0, 0, 'f', 1)
                 .arg(paddleOffsetYM() * 1000.0, 0, 'f', 1);
  }
  lines << QStringLiteral("熔体粒子间距: %1 mm").arg(dpM() * 1000.0, 0, 'f', 2);
  lines << QStringLiteral("线圈粒子间距: %1 mm").arg(displayDpCoilM() * 1000.0, 0, 'f', 2);
  lines << QStringLiteral("水冷壁粒子间距: %1 mm").arg(displayDpCoolingM() * 1000.0, 0, 'f', 2);
  return lines.join(QLatin1Char('\n'));
}
