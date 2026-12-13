#pragma once

#include "CaseProject.h"

#include <QWidget>
#include <QStringList>

class QCheckBox;
class QDoubleSpinBox;
class QSpinBox;
class QComboBox;
class QLabel;
class QFormLayout;
class QPushButton;
class QTabWidget;

/** Right-hand simulation parameters (basic / material / geometry / advanced). */
class ParamPanel : public QWidget {
    Q_OBJECT
public:
    explicit ParamPanel(QWidget *parent = nullptr);

    void loadFromProject(const CaseProject &project);
    /** Switch NC ↔ stirring: update visibility and optionally reset to that mode's defaults. */
    void setStirringMode(bool stirring, bool applyDefaults = true);
    void refreshModeHint();

    double particleSpacing() const; // meters
    double displayGaussianRadius() const;
    QString syclDevice() const;
    void setSyclDevice(const QString &device); // cpu | gpu
    double endTimeSeconds() const;
    QString heatingMode() const;          // em_frozen_q | uniform_heat | smoke_zero_q
    bool heatingEnabled() const;          // heated path (EM or uniform) on
    double absorbedPowerWatts() const;

    /** NC secondary-dev: boussinesq | none | custom */
    QString buoyancyModel() const;
    /** Stirring: true = elastic paddle (F0/F1); false = prescribed rigid. */
    bool paddleIsElastic() const;
    /** Elastic secondary-dev: neo_hookean | custom */
    QString paddleConstitutive() const;

    bool writeCheckpoints() const;
    double checkpointIntervalSeconds() const;
    int restartStep() const;
    void setRestartStep(int step);

    double meltHeightMeters() const;
    double crucibleDiameterMeters() const;
    double crucibleInnerBottomMeters() const; // fixed plan bottom
    double crucibleTopMeters() const;         // bottom + melt height
    double paddleZMinMeters() const;          // lowest paddle point (solver +Z)
    double sigmaSiemensPerMeter() const;
    double viscosityPaS() const;
    double paddleYoungsModulusPa() const;
    double paddleDensityKgM3() const;
    double paddlePoisson() const;
    QString crucibleGeometryMode() const; // stl_display | parametric_cylinder

    /** Empty if paddle height is inside crucible; otherwise Chinese warning text. */
    QString paddleHeightWarning() const;
    QStringList validateGeometry() const;

    QStringList buildRelaxArgs(const QStringList &baseArgs, const QString &bodiesCsv = QString()) const;
    QStringList buildRunArgs(const QStringList &baseArgs) const;
    void applyToProject(CaseProject &project) const;

signals:
    void parametersChanged();
    void particleSpacingChanged(double dpMeters);
    void checkRequested();
    void saveRequested();
    void pickCheckpointRequested();

private:
    QDoubleSpinBox *addDouble(QFormLayout *form, const QString &label, double min, double max, int decimals,
                              double step, const QString &suffix = QString());
    QSpinBox *addInt(QFormLayout *form, const QString &label, int min, int max, int step);
    static QStringList upsertFlag(QStringList args, const QString &key, const QString &value);
    static QStringList upsertFlag(QStringList args, const QString &key, double value, int prec = 6);
    static QStringList upsertFlag(QStringList args, const QString &key, int value);
    static QStringList removeFlag(QStringList args, const QString &key);
    static QStringList removeBareFlag(QStringList args, const QString &flag);
    static double parseFlag(const QStringList &args, const QString &key, double fallback);
    static int parseFlagInt(const QStringList &args, const QString &key, int fallback);
    void syncHeatWidgets();
    void syncGeometryWidgets();
    void syncModeVisibility();
    void applyModeDefaults(bool stirring);
    void updatePaddleHeightHint();
    static void setFormRowVisible(QFormLayout *form, QWidget *field, bool visible);

    QTabWidget *tabs_ = nullptr;
    QLabel *modeHint_ = nullptr;
    QFormLayout *basicForm_ = nullptr;
    QFormLayout *matForm_ = nullptr;
    QFormLayout *geoForm_ = nullptr;
    QFormLayout *advForm_ = nullptr;

    // Basic
    QDoubleSpinBox *meltHeightMm_ = nullptr;
    QDoubleSpinBox *t0K_ = nullptr;
    QComboBox *heatMode_ = nullptr;
    QDoubleSpinBox *powerKw_ = nullptr;
    QLabel *heatNote_ = nullptr;
    QDoubleSpinBox *hSide_ = nullptr;       // W/m2K (NC)
    QDoubleSpinBox *hBottom_ = nullptr;    // W/m2K (NC)
    QDoubleSpinBox *hFree_ = nullptr;      // W/m2K (NC)
    QDoubleSpinBox *emissivity_ = nullptr; // NC
    QDoubleSpinBox *rpm_ = nullptr;
    QComboBox *spinDir_ = nullptr;
    QComboBox *paddleElasticBox_ = nullptr; // rigid | elastic (stirring)
    QDoubleSpinBox *dpMm_ = nullptr;
    QDoubleSpinBox *endTime_ = nullptr;
    QDoubleSpinBox *stateInterval_ = nullptr;
    QComboBox *device_ = nullptr;

    // Material
    QDoubleSpinBox *sigma_ = nullptr;          // S/m
    QDoubleSpinBox *muPaS_ = nullptr;          // Pa·s
    QComboBox *buoyancyModel_ = nullptr;       // NC secondary-dev
    QComboBox *paddleConstitutive_ = nullptr;  // elastic secondary-dev
    QDoubleSpinBox *paddleEGPa_ = nullptr;     // GPa
    QDoubleSpinBox *paddleRho_ = nullptr;      // kg/m3
    QDoubleSpinBox *paddlePoisson_ = nullptr;
    QLabel *paddleMatNote_ = nullptr;
    QLabel *buoyancyNote_ = nullptr;
    QLabel *constitutiveNote_ = nullptr;

    // Geometry
    QComboBox *crucibleGeomMode_ = nullptr;    // stl_display | parametric_cylinder
    QDoubleSpinBox *crucibleDiamMm_ = nullptr;
    QLabel *crucibleFixedHint_ = nullptr;
    QDoubleSpinBox *paddleZMinMm_ = nullptr;    // lowest paddle z
    QLabel *paddleHeightHint_ = nullptr;

    // Advanced / smoke
    QSpinBox *relaxSteps_ = nullptr;
    QSpinBox *relaxVtpEvery_ = nullptr;
    QDoubleSpinBox *omegaRamp_ = nullptr;
    QDoubleSpinBox *c0_ = nullptr;
    QDoubleSpinBox *clampTop_ = nullptr;
    QDoubleSpinBox *maxWallHours_ = nullptr;
    QDoubleSpinBox *hydroSettle_ = nullptr;
    QCheckBox *writeCheckpoints_ = nullptr;
    QDoubleSpinBox *checkpointInterval_ = nullptr;
    QSpinBox *restartStep_ = nullptr;
    QPushButton *pickCheckpointBtn_ = nullptr;
    QLabel *restartHint_ = nullptr;

    bool stirring_ = false;

    // Fixed solver-frame crucible plan (matches client NC / stirring defaults).
    static constexpr double kInnerBottomM = 0.001;
    static constexpr double kAxisXPaddleM = -0.067;
};
