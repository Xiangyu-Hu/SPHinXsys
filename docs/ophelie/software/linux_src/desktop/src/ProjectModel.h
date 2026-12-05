#pragma once

#include <QJsonObject>
#include <QString>
#include <QStringList>

class ProjectModel {
public:
  bool load(const QString &casePath, QString *error);
  bool save(QString *error) const;

  QString casePath() const { return case_path_; }
  QString projectDir() const { return project_dir_; }
  QString projectName() const;
  void setProjectName(const QString &name);
  QJsonObject root() const { return root_; }
  void setRoot(const QJsonObject &o) { root_ = o; }

  bool stirringEnabled() const;
  void setStirringEnabled(bool on);
  QString mechanicsMode() const;
  void setMechanicsMode(const QString &mode);
  /** Doc248: rigid (default) | elastic */
  bool paddleIsRigid() const;

  // Basic (SI internally; UI converts)
  double meltHeightM() const;
  void setMeltHeightM(double v);
  double tInitialK() const;
  void setTInitialK(double v);
  QString thermalBoundaryMode() const;
  void setThermalBoundaryMode(const QString &mode);
  double thermalHSide() const;
  void setThermalHSide(double v);
  double thermalHBottom() const;
  void setThermalHBottom(double v);
  double thermalHFree() const;
  void setThermalHFree(double v);
  double thermalEmissivity() const;
  void setThermalEmissivity(double v);
  double thermalTCoolK() const;
  void setThermalTCoolK(double v);
  QString heatingMode() const;
  void setHeatingMode(const QString &mode);
  double meltAbsorbedPowerW() const;
  void setMeltAbsorbedPowerW(double v);
  double dpM() const;
  void setDpM(double v);
  double endTimeS() const;
  void setEndTimeS(double v);
  double outputIntervalS() const;
  void setOutputIntervalS(double v);
  QString backend() const;
  void setBackend(const QString &name);
  double rpm() const;
  void setRpm(double v);

  // Material
  double sigma() const;
  void setSigma(double v);
  double mu() const;
  void setMu(double v);
  QString sigmaModel() const;  // constant | formula | csv
  void setSigmaModel(const QString &m);
  QString sigmaFormula() const;
  void setSigmaFormula(const QString &f);
  QString sigmaCsv() const;
  void setSigmaCsv(const QString &relOrAbs);
  QString muModel() const;  // constant | frozen_at_reference_T | formula | csv
  void setMuModel(const QString &m);
  QString muFormula() const;
  void setMuFormula(const QString &f);
  QString muCsv() const;
  void setMuCsv(const QString &relOrAbs);
  double rho() const;
  void setRho(double v);
  double cp() const;
  void setCp(double v);
  double conductivity() const;
  void setConductivity(double v);
  double beta() const;
  void setBeta(double v);
  /** boussinesq | none | custom (secondary-dev slot). */
  QString buoyancyModel() const;
  void setBuoyancyModel(const QString &m);
  /** elastic only: neo_hookean | custom (secondary-dev slot). */
  QString paddleConstitutive() const;
  void setPaddleConstitutive(const QString &m);
  /** elastic only: Young modulus [Pa]. Default 2e8 (ASSUMED soft). ≤0 → binary stainless 2e11. */
  double paddleYoungsModulusPa() const;
  void setPaddleYoungsModulusPa(double v);

  // Coil / EM inputs (saved to case; wiring to solver varies by profile)
  double frequencyHz() const;
  void setFrequencyHz(double v);
  double coilCurrentA() const;
  void setCoilCurrentA(double v);

  // Stirring extras
  double paddleLowestHeightM() const;
  void setPaddleLowestHeightM(double v);
  double omegaRampS() const;
  void setOmegaRampS(double v);
  double clampTopBandM() const;
  void setClampTopBandM(double v);

  // Geometry
  double crucibleInnerDiameterM() const;
  void setCrucibleInnerDiameterM(double v);
  QString crucibleGeomMode() const;
  void setCrucibleGeomMode(const QString &mode);
  bool autoPlaceThermocouple() const;
  void setAutoPlaceThermocouple(bool on);
  /** Tip/bottom immersion below free surface (default 0.12 m = 12 cm). */
  double thermocoupleImmersionM() const;
  void setThermocoupleImmersionM(double v);
  double thermocoupleOffsetXM() const;
  double thermocoupleOffsetYM() const;
  double thermocoupleOffsetZM() const;
  void setThermocoupleOffsetM(double x, double y, double z);
  double paddleOffsetXM() const;
  double paddleOffsetYM() const;
  double paddleOffsetZM() const;
  void setPaddleOffsetM(double x, double y, double z);
  /** No stir → TC at center; with stir → mid-radius on +X (x–z plane). Honors auto flag. */
  void applyDefaultThermocouplePlacement();
  /** Stir case: default eccentric axis ≈ −67 mm (client historical), if offset still zero. */
  void applyDefaultPaddlePlacement();

  // Advanced
  int relaxSteps() const;
  void setRelaxSteps(int v);
  int vtpEvery() const;
  void setVtpEvery(int v);
  double hydroSettleS() const;
  void setHydroSettleS(double v);
  /** Doc245: exit settle when U_max < threshold (m/s); 0 disables quiet exit. */
  double hydroSettleUQuiet() const;
  void setHydroSettleUQuiet(double v);
  int hydroSettleQuietSteps() const;
  void setHydroSettleQuietSteps(int v);
  double hydroSettleMinTimeS() const;
  void setHydroSettleMinTimeS(double v);

  // Display-only particle spacing for thin coil / water-cooled wall (not solver dp)
  double displayDpCoilM() const;
  void setDisplayDpCoilM(double v);
  double displayDpCoolingM() const;
  void setDisplayDpCoolingM(double v);

  QString roleStl(const QString &role) const;
  QString roleStlRelative(const QString &role) const;
  bool setRoleStl(const QString &role, const QString &absoluteOrRelativePath, QString *error);
  QStringList assemblyRoles() const;

  QString purpose() const;
  QString acceptanceSummary() const;
  QString resultsRoot() const;
  void setResultsRoot(const QString &absolutePath);

  QString paramTitle() const;

private:
  QJsonObject ensureObject(const QString &key) const;
  void putObject(const QString &key, const QJsonObject &o);

  QString case_path_;
  QString project_dir_;
  QJsonObject root_;
};
