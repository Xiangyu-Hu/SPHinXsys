#pragma once

#include "ProjectModel.h"
#include "SolverProcess.h"

#include <QMainWindow>
#include <QMap>
#include <QPair>
#include <QVector>

class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QFormLayout;
class QLabel;
class QLineEdit;
class QListWidget;
class QPlainTextEdit;
class QProgressBar;
class QPushButton;
class QSlider;
class QSpinBox;
class QSplitter;
class QStackedWidget;
class QTabWidget;
class QTableWidget;
class QTextEdit;
class QTimer;
class QTreeWidget;
class QTreeWidgetItem;
class MonitorPlotWidget;
class VtkViewWidget;

class MainWindow : public QMainWindow {
  Q_OBJECT
public:
  explicit MainWindow(QWidget *parent = nullptr);

private slots:
  void onCaseChanged(int index);
  void onValidationChanged(int index);
  void openCustomProject();
  void saveConfig();
  void validateProject();
  void validateForRun();
  void showPrepSettingsSummary();
  void showRunSettingsSummary();
  void rescalePostLegendCurrent();
  void rescalePostLegendAllFrames();
  void changeAccessPassword();
  void openSecondaryDevDialog();
  void refreshSessionUi();
  void prepareParticles();
  void importExistingParticles();
  void runSolver();
  void stopSolver();
  void clearScene();
  void clearDisplayedParticles();
  void onMonitorSeriesChanged(int index);
  void browseResultsRoot();
  bool ensureValidatedOrWarn();
  bool runLocalValidation(QString *summary);
  void importStlForSelected();
  void onParticleStats(int count, double spacing_m);
  void onTopBackendChanged(int index);
  void clearRunMonitors();
  void refreshMonitorFromCsv();
  void pickExistingCheckpoint();
  void onGeometryItemChanged(QTreeWidgetItem *item, int column);
  void onParticleRadiusChanged(double v);
  void onColorFieldChanged(int index);
  void onRescaleLegend();
  void onClipChanged();
  void onViewModeChanged(int index);
  void setPreShowGeometryOnly();
  void setPreShowParticlesOnly();
  void setPreShowBoth();
  void setPostShowGeometryOnly();
  void setPostShowParticlesOnly();
  void setPostShowBoth();
  void refreshPostFrames();
  void loadCurrentPostFrame();
  void scheduleLoadCurrentPostFrame();
  void openRunDirectory();
  void loadVtpFile();
  void openInParaView();
  void onPostFrameChanged(int index);
  void jumpPostFirstFrame();
  void jumpPostLastFrame();
  void jumpPostFrameBySpin();
  void onStageChanged(SolverProcess::Stage stage);
  void onEventLine(const QString &line);
  void onLogLine(const QString &line);
  void onSolverFinished(int code, SolverProcess::Stage stage);
  void onFieldsChanged(const QStringList &fields);

private:
  QWidget *buildPrePage();
  QWidget *buildRunPage();
  QWidget *buildPostPage();
  QWidget *buildViewControls();
  void buildParamPanel(QWidget *host);

  void loadExample(bool stirring);
  void loadValidationExample(const QString &relDir);
  void loadProjectPath(const QString &path);
  bool isValidationProject() const;
  /** 冷坩埚搅拌 EM 验证例：允许改时长/换热/功率等（仍走专用 argv 二进制）。 */
  bool isFrenchStirringValidation() const;
  /** TEAM7 A-phi：验收看 Bz 表，不算后不展示粒子云图。 */
  bool isTeam7Validation() const;
  /** 其它专项验证仍锁参数；法国搅拌除外。 */
  bool validationPhysicsLocked() const;
  void refreshUiFromProject();
  void reloadAssemblyView();
  void applyParamsToProject();
  void applyFrenchStirringParamsFromUi();
  void refreshFrenchStirringUiFromLockedPhysics();
  void applyPrepareBodiesToProject();
  void setBusy(bool busy);
  void appendTimestepRow(const QJsonObject &o);
  void updateMeltPreviewBanner();
  void showPreparedParticles();
  void appendPrepLog(const QString &line);
  void syncBackendBoxes(const QString &backend);
  bool ensureGpuAvailableOrWarn();
  void refreshParticleInfoLabel();
  QString latestPreparedDir() const;
  QStringList selectedPrepareBodies() const;
  void warnIfRadiusConflicts(double spacing_m, bool force_dialog);
  bool checkParticleSpacingAgainstSetting(double spacing_m, QString *detail) const;
  QString defaultProjectName(bool stirring) const;
  QString userProjectsRoot() const;
  bool projectNamePathConflict(const QString &name, QString *conflict_path) const;
  void applyDefaultProjectNameIfNeeded(bool stirring);
  void applyElectromagneticHeatingDefaults();
  void applyHeatingModeUi();
  void applyPaddleModeUi();
  void applyCoolingBoundaryPreset(bool fill_defaults);
  void setValidationParamsLocked(bool locked);
  void showValidationReportSummary(const QString &runDir);
  QString formatProbeTemperatureSummary(const QString &runDir) const;
  void refreshGeometryOffsetSpinsFromProject();
  void applyGeometryOffsetsToView();
  void loadPostCurvesFromRunDir(const QString &runDir);
  void snapshotPreGeomTreeChecks();
  void applyPreGeomTreeChecksForMode();
  void setBusyProgress(bool on, const QString &text = QString(), int pct = -1);
  void syncGeomTreeVisibilityToView();
  void syncPostTreeVisibilityToView();
  bool ensurePostGeometryLoaded();
  void rebuildPostFrameIndex(const QStringList &paths);
  static bool isIgnoredPostVtpName(const QString &fileName);
  static QString postSeriesKey(const QString &fileName, qint64 *step_out);

  QString linuxSrcRoot() const;
  QString defaultSolverPath() const;
  QString cadImportToolPath() const;
  /** STEP/IGES → STL. Tries closed-volume first; on VOLUME_OPEN retries preview (open shell). */
  bool convertCadToStl(const QString &cadPath, const QString &stlOutPath, const QString &reportPath,
                       QString *error, QString *info = nullptr) const;
  QString projectPreparedDir() const;
  QString newRunDir() const;
  QString latestPreparedReloadDir() const;

  ProjectModel project_;
  SolverProcess solver_;
  QString current_run_dir_;
  QStringList post_frames_;  // flat paths for color scan
  QVector<qint64> post_steps_;  // sorted timesteps for animation
  QMap<QString, QVector<QPair<qint64, QString>>> post_series_;  // series -> (step,path)
  QStringList post_series_order_;
  bool awaiting_prepare_ = false;
  bool awaiting_run_ = false;
  bool validated_ok_ = false;
  bool prep_check_acked_ = false;
  bool run_check_acked_ = false;
  bool case_allows_stir_toggle_ = false;
  QString post_color_field_;
  QMap<QString, bool> post_visibility_;
  bool post_legend_locked_ = false;
  double post_legend_min_ = 0;
  double post_legend_max_ = 1;
  double last_measured_spacing_m_ = 0;
  bool post_geom_loaded_ = false;
  bool post_loading_ = false;
  int post_display_mode_ = 2;  // 0 geom 1 particles 2 both
  int pre_display_mode_ = 2;
  QMap<QString, bool> pre_geom_user_check_;  // 装配树用户勾选记忆（模式切换时恢复）

  // Top
  QComboBox *case_box_ = nullptr;
  QComboBox *validation_box_ = nullptr;  // 专项算例下拉
  QLabel *validation_label_ = nullptr;
  QComboBox *top_backend_box_ = nullptr;
  QTabWidget *main_tabs_ = nullptr;

  VtkViewWidget *view_pre_ = nullptr;
  VtkViewWidget *view_post_ = nullptr;
  QTreeWidget *geom_tree_ = nullptr;
  QComboBox *view_mode_ = nullptr;  // 仅几何 / 仅粒子 / 几何+粒子
  QDoubleSpinBox *radius_spin_ = nullptr;
  QSlider *radius_slider_ = nullptr;
  QComboBox *clip_box_ = nullptr;
  QSlider *clip_frac_slider_ = nullptr;
  QComboBox *field_box_ = nullptr;
  QLabel *legend_hint_ = nullptr;
  QLabel *melt_banner_ = nullptr;

  QCheckBox *stir_box_ = nullptr;
  QComboBox *paddle_mode_box_ = nullptr;  // Doc248: 刚体(默认) / 弹性
  QLabel *paddle_mode_label_ = nullptr;
  QComboBox *paddle_constitutive_box_ = nullptr;  // neo_hookean | custom (elastic only)
  QLabel *paddle_constitutive_label_ = nullptr;
  QDoubleSpinBox *paddle_young_spin_ = nullptr;  // Pa, elastic only
  QLabel *paddle_young_label_ = nullptr;
  QTextEdit *prep_hint_ = nullptr;
  QTreeWidget *body_gen_tree_ = nullptr;
  QLabel *particle_info_ = nullptr;
  QPlainTextEdit *prep_log_ = nullptr;
  QSplitter *pre_split_ = nullptr;

  QLabel *param_title_ = nullptr;
  QLineEdit *project_name_edit_ = nullptr;
  QTabWidget *param_tabs_ = nullptr;
  QDoubleSpinBox *melt_mm_ = nullptr;
  QDoubleSpinBox *t0_spin_ = nullptr;
  QComboBox *heat_mode_ = nullptr;
  QComboBox *cooling_mode_ = nullptr;
  QDoubleSpinBox *h_side_spin_ = nullptr;
  QDoubleSpinBox *h_bottom_spin_ = nullptr;
  QDoubleSpinBox *h_free_spin_ = nullptr;
  QDoubleSpinBox *emissivity_spin_ = nullptr;
  QDoubleSpinBox *t_cool_spin_ = nullptr;
  QLabel *cooling_note_ = nullptr;
  QLabel *heating_note_ = nullptr;
  QDoubleSpinBox *power_kw_ = nullptr;
  QDoubleSpinBox *dp_mm_ = nullptr;
  QDoubleSpinBox *end_spin_ = nullptr;
  QDoubleSpinBox *out_int_spin_ = nullptr;
  QComboBox *backend_box_ = nullptr;
  QDoubleSpinBox *rpm_spin_ = nullptr;
  QDoubleSpinBox *sigma_spin_ = nullptr;
  QComboBox *sigma_model_ = nullptr;
  QLineEdit *sigma_csv_edit_ = nullptr;
  QDoubleSpinBox *mu_spin_ = nullptr;
  QComboBox *mu_model_ = nullptr;
  QLineEdit *mu_csv_edit_ = nullptr;
  QDoubleSpinBox *rho_spin_ = nullptr;
  QDoubleSpinBox *cp_spin_ = nullptr;
  QDoubleSpinBox *k_spin_ = nullptr;
  QDoubleSpinBox *beta_spin_ = nullptr;
  QComboBox *buoyancy_model_box_ = nullptr;  // boussinesq | none | custom (NC)
  QDoubleSpinBox *freq_spin_ = nullptr;
  QDoubleSpinBox *current_spin_ = nullptr;
  QDoubleSpinBox *paddle_h_mm_ = nullptr;
  QDoubleSpinBox *ramp_spin_ = nullptr;
  QComboBox *crucible_mode_ = nullptr;
  QDoubleSpinBox *id_mm_ = nullptr;
  QDoubleSpinBox *display_dp_coil_mm_ = nullptr;
  QDoubleSpinBox *display_dp_cooling_mm_ = nullptr;
  QDoubleSpinBox *clamp_top_mm_ = nullptr;
  QCheckBox *auto_place_tc_ = nullptr;
  QDoubleSpinBox *tc_immerse_mm_ = nullptr;
  QDoubleSpinBox *tc_x_mm_ = nullptr;
  QDoubleSpinBox *tc_y_mm_ = nullptr;
  QDoubleSpinBox *tc_z_mm_ = nullptr;
  QDoubleSpinBox *paddle_x_mm_ = nullptr;
  QDoubleSpinBox *paddle_y_mm_ = nullptr;
  QDoubleSpinBox *paddle_z_mm_ = nullptr;
  QSpinBox *relax_spin_ = nullptr;
  QSpinBox *vtp_every_spin_ = nullptr;
  QDoubleSpinBox *hydro_spin_ = nullptr;
  QDoubleSpinBox *hydro_u_quiet_spin_ = nullptr;
  QSpinBox *hydro_quiet_steps_spin_ = nullptr;
  QDoubleSpinBox *hydro_min_time_spin_ = nullptr;
  QCheckBox *write_checkpoints_box_ = nullptr;
  QDoubleSpinBox *checkpoint_interval_spin_ = nullptr;
  QSpinBox *restart_step_spin_ = nullptr;
  QPushButton *pick_checkpoint_btn_ = nullptr;
  QLineEdit *results_root_edit_ = nullptr;
  QPlainTextEdit *project_info_ = nullptr;

  VtkViewWidget *view_run_ = nullptr;
  QComboBox *run_backend_box_ = nullptr;
  QLabel *run_status_ = nullptr;
  QTabWidget *monitor_tabs_ = nullptr;
  QPlainTextEdit *timestep_console_ = nullptr;
  QTableWidget *timestep_table_ = nullptr;
  QPlainTextEdit *monitor_text_ = nullptr;
  MonitorPlotWidget *monitor_plot_ = nullptr;
  QComboBox *monitor_series_box_ = nullptr;
  QPlainTextEdit *log_text_ = nullptr;
  QSplitter *run_split_ = nullptr;
  QLabel *live_t_ = nullptr;
  QLabel *live_n_ = nullptr;
  QLabel *live_dt_ = nullptr;
  QLabel *live_umax_ = nullptr;
  QLabel *live_wall_ = nullptr;
  QLabel *live_res_ = nullptr;
  bool gpu_availability_checked_ = false;
  bool gpu_available_ = false;

  QComboBox *frame_box_ = nullptr;
  QSlider *frame_slider_ = nullptr;
  QSpinBox *frame_jump_spin_ = nullptr;
  QTreeWidget *frame_tree_ = nullptr;
  QTreeWidget *post_geom_tree_ = nullptr;
  QDoubleSpinBox *post_radius_ = nullptr;
  QSlider *post_radius_slider_ = nullptr;
  QComboBox *post_field_ = nullptr;
  QComboBox *post_clip_ = nullptr;
  QSlider *post_clip_frac_ = nullptr;
  QTabWidget *post_view_tabs_ = nullptr;
  MonitorPlotWidget *post_curve_plot_ = nullptr;
  QComboBox *post_curve_series_ = nullptr;
  QLabel *post_curve_hint_ = nullptr;
  QString paraview_path_;
  QTimer *post_frame_timer_ = nullptr;

  QLabel *status_mode_ = nullptr;
  QLabel *status_user_ = nullptr;
  QLabel *status_stage_ = nullptr;
  QLabel *busy_label_ = nullptr;
  QProgressBar *busy_bar_ = nullptr;
  QPushButton *pwd_btn_ = nullptr;
};
