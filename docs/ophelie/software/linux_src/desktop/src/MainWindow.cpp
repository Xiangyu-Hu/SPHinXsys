#include "MainWindow.h"
#include "MonitorPlotWidget.h"
#include "AuthStore.h"
#include "PasswordDialog.h"
#include "SecondaryDevDialog.h"
#include "VtkViewWidget.h"

#include <algorithm>
#include <cmath>
#include <functional>

#include <QPointF>

#include <QCheckBox>
#include <QColor>
#include <QComboBox>
#include <QSet>
#include <QCoreApplication>
#include <QDateTime>
#include <QDesktopServices>
#include <QDir>
#include <QDoubleSpinBox>
#include <QFile>
#include <QFileDialog>
#include <QFileInfo>
#include <QList>
#include <QFormLayout>
#include <QFrame>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonValue>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QMenuBar>
#include <QMenu>
#include <QAction>
#include <QMessageBox>
#include <QDialog>
#include <QDialogButtonBox>
#include <QScrollArea>
#include <QPlainTextEdit>
#include <QProcess>
#include <QPushButton>
#include <QScrollBar>
#include <QSizePolicy>
#include <QSlider>
#include <QSpinBox>
#include <QStandardPaths>
#include <QSplitter>
#include <QStatusBar>
#include <QTabWidget>
#include <QTimer>
#include <QProgressBar>
#include <QRegularExpression>
#include <QSet>
#include <QVariant>
#include <algorithm>
#include <QApplication>
#include <QEventLoop>
#include <QTableWidget>
#include <QTextEdit>
#include <QTreeWidget>
#include <QTreeWidgetItem>
#include <QUrl>
#include <QVBoxLayout>

namespace {
struct RoleColor {
  const char *role;
  const char *label;
  double r, g, b, a;
};
// Match Windows delivery colors
constexpr RoleColor kColors[] = {
    // NC formal CAD: glass_NC.STL = melt computational domain (display); not cooling pipes.
    {"crucible", "熔体计算域", 0.82, 0.86, 0.92, 0.45},
    {"coil", "感应线圈", 0.92, 0.48, 0.12, 0.95},
    {"cooling_pipes", "水冷壁", 0.18, 0.45, 0.95, 0.88},
    {"thermocouple", "热电偶", 0.95, 0.82, 0.15, 1.0},
    // 显示只用外观桨；paddle_solver 仅求解用，不再叠第二把桨
    {"paddle", "搅拌桨", 0.90, 0.88, 0.25, 1.0},
};

QWidget *makeAxisNudgeRow(QDoubleSpinBox *spin, double step_mm, QObject *ctx, const std::function<void()> &on_edit) {
  auto *row = new QWidget;
  auto *hl = new QHBoxLayout(row);
  hl->setContentsMargins(0, 0, 0, 0);
  auto *m = new QPushButton(QStringLiteral("◀"));
  auto *p = new QPushButton(QStringLiteral("▶"));
  m->setFixedWidth(28);
  p->setFixedWidth(28);
  m->setToolTip(QStringLiteral("减小 %1 mm").arg(step_mm));
  p->setToolTip(QStringLiteral("增大 %1 mm").arg(step_mm));
  hl->addWidget(m);
  hl->addWidget(spin, 1);
  hl->addWidget(p);
  QObject::connect(m, &QPushButton::clicked, ctx, [spin, step_mm, on_edit] {
    spin->setValue(spin->value() - step_mm);
    on_edit();
  });
  QObject::connect(p, &QPushButton::clicked, ctx, [spin, step_mm, on_edit] {
    spin->setValue(spin->value() + step_mm);
    on_edit();
  });
  QObject::connect(spin, QOverload<double>::of(&QDoubleSpinBox::valueChanged), ctx, [on_edit](double) { on_edit(); });
  return row;
}

QString roleFileName(const ProjectModel &p, const QString &role) {
  return QFileInfo(p.roleStl(role)).fileName();
}
}  // namespace

MainWindow::MainWindow(QWidget *parent) : QMainWindow(parent) {
  setWindowTitle(QStringLiteral("冷坩埚数值模拟统一计算软件"));
  setWindowIcon(QApplication::windowIcon());
  resize(1480, 920);
  // Avoid clipped controls on smaller laptop screens / scaled displays.
  setMinimumSize(1100, 700);
  solver_.setSolverPath(defaultSolverPath());

  auto *central = new QWidget;
  setCentralWidget(central);
  auto *root = new QVBoxLayout(central);
  root->setContentsMargins(8, 8, 8, 8);
  root->setSpacing(6);

  auto *product_title = new QLabel(QStringLiteral("冷坩埚数值模拟统一计算软件"));
  product_title->setStyleSheet(QStringLiteral("font-size:16px;font-weight:600;"));
  root->addWidget(product_title);

  auto *top = new QHBoxLayout;
  top->addWidget(new QLabel(QStringLiteral("工况")));
  case_box_ = new QComboBox;
  case_box_->addItem(QStringLiteral("自然对流"), QStringLiteral("nc"));
  case_box_->addItem(QStringLiteral("机械搅拌"), QStringLiteral("stir"));
  case_box_->setToolTip(
      QStringLiteral("出厂工况：\n"
                     "· 自然对流 — 温场初场 + 周期 EM + 目标吸收功率\n"
                     "· 机械搅拌 — 默认刚体桨；可在参数里改选弹性（高级）"));
  case_box_->setMinimumWidth(180);
  top->addWidget(case_box_);
  top->addSpacing(12);
  validation_label_ = new QLabel(QStringLiteral("算例"));
  top->addWidget(validation_label_);
  validation_box_ = new QComboBox;
  validation_box_->addItem(QStringLiteral("（无 — 使用上方主工况）"), QString());
  validation_box_->addItem(QStringLiteral("冷坩埚搅拌 EM"), QStringLiteral("french_stirring_em"));
  validation_box_->addItem(QStringLiteral("TEAM7 A-phi"), QStringLiteral("team7_aphi"));
  validation_box_->addItem(QStringLiteral("圆柱趋肤"), QStringLiteral("analytic_cylinder"));
  validation_box_->addItem(QStringLiteral("方腔自然对流"), QStringLiteral("dvd_cavity"));
  validation_box_->addItem(QStringLiteral("方腔加热"), QStringLiteral("cavity_heating"));
  validation_box_->addItem(QStringLiteral("Zheng 共轭换热"), QStringLiteral("zheng_fig12"));
  validation_box_->addItem(QStringLiteral("内域粘性二阶"), QStringLiteral("order_viscous"));
  validation_box_->addItem(QStringLiteral("内域导热二阶"), QStringLiteral("order_heat"));
  validation_box_->addItem(QStringLiteral("FZG 机械搅拌速度"), QStringLiteral("fzg_typec_piv"));
  validation_box_->setToolTip(
      QStringLiteral("专项算例（与主工况二选一）。\n"
                     "冷坩埚搅拌 EM：Qmax；TEAM7：A2–B2 0° Bz（不算后不展示云图）；"
                     "FZG：现场求解；逐点部分偏置到≈5.9%（≤7%）。\n"
                     "对比写入 validation_report.json / metrics/；后处理看曲线/VTP。"));
  validation_box_->setMinimumWidth(200);
  top->addWidget(validation_box_);
  top->addSpacing(16);
  top->addWidget(new QLabel(QStringLiteral("计算设备")));
  top_backend_box_ = new QComboBox;
  top_backend_box_->addItem(QStringLiteral("GPU (NVIDIA SYCL)"), QStringLiteral("nvidia_sycl_gpu"));
  top_backend_box_->addItem(QStringLiteral("CPU (SYCL OpenCL)"), QStringLiteral("sycl_cpu"));
  top_backend_box_->setToolTip(QStringLiteral("无 GPU 时选 GPU 会在运行前报错，不会静默改用 CPU"));
  top->addWidget(top_backend_box_);
  top->addStretch();
  root->addLayout(top);

  main_tabs_ = new QTabWidget;
  main_tabs_->addTab(buildPrePage(), QStringLiteral("前处理"));
  main_tabs_->addTab(buildRunPage(), QStringLiteral("计算"));
  main_tabs_->addTab(buildPostPage(), QStringLiteral("后处理"));
  root->addWidget(main_tabs_, 1);
  QTimer::singleShot(0, this, [this] { showMaximized(); });

  status_mode_ = new QLabel(QStringLiteral("模式: —"));
  status_user_ = new QLabel(QStringLiteral("用户: —"));
  status_stage_ = new QLabel(QStringLiteral("状态: idle"));
  busy_label_ = new QLabel;
  busy_label_->setVisible(false);
  busy_bar_ = new QProgressBar;
  busy_bar_->setVisible(false);
  busy_bar_->setMaximumWidth(160);
  busy_bar_->setTextVisible(true);
  statusBar()->addWidget(status_mode_);
  statusBar()->addWidget(status_user_);
  statusBar()->addPermanentWidget(busy_label_);
  statusBar()->addPermanentWidget(busy_bar_);
  statusBar()->addPermanentWidget(status_stage_);

  post_frame_timer_ = new QTimer(this);
  post_frame_timer_->setSingleShot(true);
  post_frame_timer_->setInterval(80);
  connect(post_frame_timer_, &QTimer::timeout, this, &MainWindow::loadCurrentPostFrame);

  connect(case_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, &MainWindow::onCaseChanged);
  connect(validation_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this,
          &MainWindow::onValidationChanged);
  connect(top_backend_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, &MainWindow::onTopBackendChanged);
  connect(&solver_, &SolverProcess::stageChanged, this, &MainWindow::onStageChanged);
  connect(&solver_, &SolverProcess::eventLine, this, &MainWindow::onEventLine);
  connect(&solver_, &SolverProcess::logLine, this, &MainWindow::onLogLine);
  connect(&solver_, &SolverProcess::finished, this, &MainWindow::onSolverFinished);
  connect(main_tabs_, &QTabWidget::currentChanged, this, [this](int index) {
    // 切到「计算」页时把前处理的显示模式同步到 view_run_，避免仅粒子模式下仍见几何
    if (index == 1) syncGeomTreeVisibilityToView();
  });

  // Default: client NC example
  case_box_->blockSignals(true);
  case_box_->setCurrentIndex(0);
  case_box_->blockSignals(false);
  loadExample(false);
  refreshSessionUi();
}

QWidget *MainWindow::buildViewControls() {
  auto *box = new QWidget;
  auto *lay = new QVBoxLayout(box);
  lay->setContentsMargins(0, 0, 0, 0);

  auto *mode_row = new QHBoxLayout;
  view_mode_ = new QComboBox;
  view_mode_->addItem(QStringLiteral("仅几何"), 0);
  view_mode_->addItem(QStringLiteral("仅粒子"), 1);
  view_mode_->addItem(QStringLiteral("几何+粒子"), 2);
  view_mode_->setToolTip(QStringLiteral("一键切换整体显示；左侧勾选仍可单独控制每个对象。"));
  mode_row->addWidget(new QLabel(QStringLiteral("显示")));
  mode_row->addWidget(view_mode_);
  auto *btn_g = new QPushButton(QStringLiteral("仅几何"));
  auto *btn_p = new QPushButton(QStringLiteral("仅粒子"));
  auto *btn_b = new QPushButton(QStringLiteral("几何+粒子"));
  mode_row->addWidget(btn_g);
  mode_row->addWidget(btn_p);
  mode_row->addWidget(btn_b);
  mode_row->addStretch();
  lay->addLayout(mode_row);
  connect(btn_g, &QPushButton::clicked, this, &MainWindow::setPreShowGeometryOnly);
  connect(btn_p, &QPushButton::clicked, this, &MainWindow::setPreShowParticlesOnly);
  connect(btn_b, &QPushButton::clicked, this, &MainWindow::setPreShowBoth);

  melt_banner_ = new QLabel;
  melt_banner_->setWordWrap(true);
  melt_banner_->setStyleSheet(QStringLiteral("background:#3a3a3a;color:#ddd;padding:4px;"));
  lay->addWidget(melt_banner_);

  auto *split = new QSplitter;
  geom_tree_ = new QTreeWidget;
  geom_tree_->setHeaderLabels({QStringLiteral("装配"), QStringLiteral("文件")});
  geom_tree_->setMinimumWidth(200);
  geom_tree_->setMaximumWidth(280);
  view_pre_ = new VtkViewWidget;
  split->addWidget(geom_tree_);
  split->addWidget(view_pre_);
  split->setStretchFactor(1, 1);
  lay->addWidget(split, 1);

  auto *ctrl = new QHBoxLayout;
  ctrl->addWidget(new QLabel(QStringLiteral("粒子高斯半径")));
  radius_slider_ = new QSlider(Qt::Horizontal);
  radius_slider_->setRange(1, 200);  // 0.0001 .. 0.0200 m
  radius_slider_->setValue(50);
  radius_spin_ = new QDoubleSpinBox;
  radius_spin_->setDecimals(5);
  radius_spin_->setRange(0.0001, 0.05);
  radius_spin_->setSingleStep(0.0005);
  radius_spin_->setValue(0.005);
  radius_spin_->setSuffix(QStringLiteral(" m"));
  ctrl->addWidget(radius_slider_, 1);
  ctrl->addWidget(radius_spin_);
  ctrl->addWidget(new QLabel(QStringLiteral("切片")));
  clip_box_ = new QComboBox;
  clip_box_->addItems({QStringLiteral("关"), QStringLiteral("X平面"), QStringLiteral("Y平面"), QStringLiteral("Z平面")});
  ctrl->addWidget(clip_box_);
  clip_frac_slider_ = new QSlider(Qt::Horizontal);
  clip_frac_slider_->setRange(0, 100);
  clip_frac_slider_->setValue(50);
  clip_frac_slider_->setToolTip(QStringLiteral("切片位置（沿轴向 0–100%）"));
  ctrl->addWidget(clip_frac_slider_);
  ctrl->addWidget(new QLabel(QStringLiteral("着色场")));
  field_box_ = new QComboBox;
  field_box_->addItem(QStringLiteral("纯色 (不上色)"), QString());
  ctrl->addWidget(field_box_);
  auto *rescale = new QPushButton(QStringLiteral("色标按数据重标定"));
  ctrl->addWidget(rescale);
  auto *reset = new QPushButton(QStringLiteral("重置视角"));
  ctrl->addWidget(reset);
  lay->addLayout(ctrl);
  legend_hint_ = new QLabel(QStringLiteral("色标: 蓝 → 红 (低 → 高)"));
  lay->addWidget(legend_hint_);

  connect(geom_tree_, &QTreeWidget::itemChanged, this, &MainWindow::onGeometryItemChanged);
  connect(view_mode_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, &MainWindow::onViewModeChanged);
  connect(radius_spin_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, &MainWindow::onParticleRadiusChanged);
  connect(radius_slider_, &QSlider::valueChanged, this, [this](int v) {
    radius_spin_->blockSignals(true);
    radius_spin_->setValue(v * 0.0001);
    radius_spin_->blockSignals(false);
    onParticleRadiusChanged(radius_spin_->value());
  });
  connect(field_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, &MainWindow::onColorFieldChanged);
  connect(rescale, &QPushButton::clicked, this, &MainWindow::onRescaleLegend);
  connect(clip_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, &MainWindow::onClipChanged);
  connect(clip_frac_slider_, &QSlider::valueChanged, this, [this](int v) {
    if (view_pre_) view_pre_->setClipOriginFraction(v / 100.0);
  });
  connect(reset, &QPushButton::clicked, view_pre_, &VtkViewWidget::resetCamera);
  connect(view_pre_, &VtkViewWidget::fieldsChanged, this, &MainWindow::onFieldsChanged);
  connect(view_pre_, &VtkViewWidget::particleStatsChanged, this, &MainWindow::onParticleStats);
  return box;
}

void MainWindow::buildParamPanel(QWidget *host) {
  auto *lay = new QVBoxLayout(host);
  param_title_ = new QLabel;
  param_title_->setWordWrap(true);
  param_title_->setStyleSheet(QStringLiteral("font-weight:600;"));
  lay->addWidget(param_title_);

  param_tabs_ = new QTabWidget;
  // Basic
  auto *basic = new QWidget;
  auto *bf = new QFormLayout(basic);
  project_name_edit_ = new QLineEdit;
  project_name_edit_->setPlaceholderText(QStringLiteral("默认：自然对流算例01 / 机械搅拌算例01"));
  bf->addRow(QStringLiteral("项目名称"), project_name_edit_);
  connect(project_name_edit_, &QLineEdit::textEdited, this, [this](const QString &) {
    validated_ok_ = false;
    prep_check_acked_ = false;
    run_check_acked_ = false;
  });
  melt_mm_ = new QDoubleSpinBox;
  melt_mm_->setRange(10, 500);
  melt_mm_->setDecimals(1);
  melt_mm_->setSuffix(QStringLiteral(" mm"));
  // Doc248 C0 / 出厂自然对流：勿用 QDoubleSpinBox 量程下限当“默认值”（易被误认为正式物性）。
  melt_mm_->setValue(230.0);
  t0_spin_ = new QDoubleSpinBox;
  t0_spin_->setRange(300, 2500);
  t0_spin_->setDecimals(1);
  t0_spin_->setSuffix(QStringLiteral(" K"));
  t0_spin_->setValue(1273.15);
  heat_mode_ = new QComboBox;
  heat_mode_->addItem(QStringLiteral("无加热 / 等温"), QStringLiteral("none"));
  heat_mode_->addItem(QStringLiteral("电磁加热（周期 EM）"), QStringLiteral("fixed_absorbed_power"));
  heat_mode_->addItem(QStringLiteral("电磁加热（spatial frozen Q）"), QStringLiteral("spatial_frozen_q"));
  heat_mode_->addItem(QStringLiteral("目标体积热（搅拌 ASSUMED）"), QStringLiteral("assumed_volumetric"));
  heat_mode_->addItem(QStringLiteral("规定体积热 (F1 弹性)"), QStringLiteral("prescribed_volume_heat"));
  heat_mode_->setCurrentIndex(1);  // 自然对流出厂：周期 EM
  power_kw_ = new QDoubleSpinBox;
  power_kw_->setRange(0, 500);
  power_kw_->setDecimals(1);
  power_kw_->setSuffix(QStringLiteral(" kW"));
  power_kw_->setValue(18.0);
  dp_mm_ = new QDoubleSpinBox;
  dp_mm_->setRange(1, 50);
  dp_mm_->setDecimals(2);
  dp_mm_->setSuffix(QStringLiteral(" mm"));
  dp_mm_->setValue(10.0);
  end_spin_ = new QDoubleSpinBox;
  end_spin_->setRange(0.001, 100000);
  end_spin_->setDecimals(3);
  end_spin_->setSuffix(QStringLiteral(" s"));
  end_spin_->setValue(10.0);
  end_spin_->setToolTip(
      QStringLiteral("模拟物理时长。自然对流出厂默认约 10 s 工程短窗；长持可设更大值。\n"
                     "长跑请开启断点并预留足够墙钟时间。\n"
                     "（注：旧版 float 时间在 t≈8192 s 会卡死；请用已修复时间累加的 nc_run。）"));
  out_int_spin_ = new QDoubleSpinBox;
  // Long NC holds may use larger frame intervals (e.g. end=5000 s → out≈10–50 s).
  out_int_spin_->setRange(0.001, 100000);
  out_int_spin_->setDecimals(3);
  out_int_spin_->setSuffix(QStringLiteral(" s"));
  out_int_spin_->setValue(1.0);
  // backend_box_ kept as sync mirror of top_backend_box_ (not shown in basic form)
  backend_box_ = new QComboBox;
  backend_box_->addItem(QStringLiteral("GPU"), QStringLiteral("nvidia_sycl_gpu"));
  backend_box_->addItem(QStringLiteral("CPU"), QStringLiteral("sycl_cpu"));
  backend_box_->hide();
  rpm_spin_ = new QDoubleSpinBox;
  rpm_spin_->setRange(0, 1000);
  rpm_spin_->setDecimals(2);
  rpm_spin_->setSuffix(QStringLiteral(" rpm"));
  rpm_spin_->setValue(10.0);
  paddle_h_mm_ = new QDoubleSpinBox;
  paddle_h_mm_->setRange(0, 500);
  paddle_h_mm_->setDecimals(1);
  paddle_h_mm_->setSuffix(QStringLiteral(" mm"));
  paddle_h_mm_->setValue(180.0);
  ramp_spin_ = new QDoubleSpinBox;
  ramp_spin_->setRange(0, 10);
  ramp_spin_->setDecimals(3);
  ramp_spin_->setSuffix(QStringLiteral(" s"));
  ramp_spin_->setValue(0.05);
  bf->addRow(QStringLiteral("液位"), melt_mm_);
  melt_mm_->setToolTip(
      QStringLiteral("熔体自由液面高度（自坩埚内底起）。\n"
                     "机械搅拌：产品桨叶最低约 180 mm，液位须明显高于桨底才能浸没桨叶；\n"
                     "杯壳外高约 250 mm，搅拌案默认液位 230 mm。"));
  paddle_h_mm_->setToolTip(
      QStringLiteral("桨叶最低点高度（自坩埚外底起，产品 CAD 约 180 mm）。\n"
                     "这是装配位置，不是「浸深」；浸深 = 液位 − 本值。"));
  bf->addRow(QStringLiteral("初始温度"), t0_spin_);
  bf->addRow(QStringLiteral("加热模式"), heat_mode_);
  // 吸收功率 / 线圈参数紧挨加热模式，切换时灰显看得见（勿只放在「材料」页）。
  bf->addRow(QStringLiteral("熔体吸收功率"), power_kw_);
  power_kw_->setToolTip(
      QStringLiteral("目标焦耳热 / 熔体吸收功率（写入 target_absorbed_power_W / heat_power_W）。\n"
                     "自然对流 默认 18 kW；机械搅拌默认 15 kW。均为工程 ASSUMED，勿标文献 PASS。"));
  bf->addRow(QStringLiteral("线圈频率"), freq_spin_ = new QDoubleSpinBox);
  freq_spin_->setRange(1e3, 1e7);
  freq_spin_->setDecimals(0);
  freq_spin_->setSuffix(QStringLiteral(" Hz"));
  freq_spin_->setValue(100000.0);
  freq_spin_->setToolTip(QStringLiteral("仅电磁加热使用。默认 100 kHz。"));
  bf->addRow(QStringLiteral("线圈电流"), current_spin_ = new QDoubleSpinBox);
  current_spin_->setRange(0, 1e5);
  current_spin_->setDecimals(1);
  current_spin_->setSuffix(QStringLiteral(" A"));
  current_spin_->setValue(800.0);
  current_spin_->setToolTip(QStringLiteral("仅电磁加热使用（演示种子电流）。"));
  heating_note_ = new QLabel;
  heating_note_->setWordWrap(true);
  bf->addRow(heating_note_);
  cooling_mode_ = new QComboBox;
  cooling_mode_->addItem(QStringLiteral("水冷坩埚 Robin（文献默认）"), QStringLiteral("french_natural"));
  cooling_mode_->addItem(QStringLiteral("绝热（无壁面散热）"), QStringLiteral("adiabatic"));
  cooling_mode_->addItem(QStringLiteral("等温壁（边界钉在 T0）"), QStringLiteral("isothermal_wall"));
  cooling_mode_->setToolTip(
      QStringLiteral("熔体热边界条件。水冷 Robin 在 15 kW 时常净散热导致整体降温；\n"
                     "电磁加热演示升温请选「绝热」。等温壁把边界粒子钉在初始温度 T0。"));
  h_side_spin_ = new QDoubleSpinBox;
  h_side_spin_->setRange(0, 5000);
  h_side_spin_->setDecimals(1);
  h_side_spin_->setSuffix(QStringLiteral(" W/m²K"));
  h_side_spin_->setValue(70.0);
  h_bottom_spin_ = new QDoubleSpinBox;
  h_bottom_spin_->setRange(0, 5000);
  h_bottom_spin_->setDecimals(1);
  h_bottom_spin_->setSuffix(QStringLiteral(" W/m²K"));
  h_bottom_spin_->setValue(35.0);
  h_free_spin_ = new QDoubleSpinBox;
  h_free_spin_->setRange(0, 5000);
  h_free_spin_->setDecimals(1);
  h_free_spin_->setSuffix(QStringLiteral(" W/m²K"));
  h_free_spin_->setValue(10.0);
  emissivity_spin_ = new QDoubleSpinBox;
  emissivity_spin_->setRange(0, 1);
  emissivity_spin_->setDecimals(3);
  emissivity_spin_->setValue(0.4);
  t_cool_spin_ = new QDoubleSpinBox;
  t_cool_spin_->setRange(200, 2500);
  t_cool_spin_->setDecimals(1);
  t_cool_spin_->setSuffix(QStringLiteral(" K"));
  t_cool_spin_->setValue(300.0);
  cooling_note_ = new QLabel;
  cooling_note_->setWordWrap(true);
  bf->addRow(QStringLiteral("冷却边界"), cooling_mode_);
  bf->addRow(QStringLiteral("侧壁换热 h_side"), h_side_spin_);
  bf->addRow(QStringLiteral("底面换热 h_bottom"), h_bottom_spin_);
  bf->addRow(QStringLiteral("自由面换热 h_free"), h_free_spin_);
  bf->addRow(QStringLiteral("辐射发射率 ε"), emissivity_spin_);
  bf->addRow(QStringLiteral("冷却/环境温度"), t_cool_spin_);
  bf->addRow(cooling_note_);
  connect(cooling_mode_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this](int) {
    validated_ok_ = false;
    prep_check_acked_ = false;
    run_check_acked_ = false;
    applyCoolingBoundaryPreset(true);
  });
  bf->addRow(QStringLiteral("熔体粒子间距"), dp_mm_);
  dp_mm_->setToolTip(QStringLiteral("熔体求解粒子间距。出厂自然对流默认 10 mm。"));
  bf->addRow(QStringLiteral("模拟时长"), end_spin_);
  bf->addRow(QStringLiteral("后处理帧间隔"), out_int_spin_);
  out_int_spin_->setToolTip(
      QStringLiteral("正式计算阶段写入 VTP 的物理时间间隔（--state-record-interval）。\n"
                     "后处理帧数 ≈ 模拟时长 ÷ 本间隔（另含首末帧）。\n"
                     "例：时长 10 s、间隔 1 s → 约 10 帧。\n"
                     "注意：高级里「前处理松弛 VTP 间隔（步）」只给生成粒子/松弛用，不控制结果帧。"));
  results_root_edit_ = new QLineEdit;
  results_root_edit_->setPlaceholderText(QStringLiteral("留空=项目下 runs/；可填本机绝对路径"));
  auto *res_row = new QWidget;
  auto *res_l = new QHBoxLayout(res_row);
  res_l->setContentsMargins(0, 0, 0, 0);
  res_l->addWidget(results_root_edit_, 1);
  auto *res_browse = new QPushButton(QStringLiteral("浏览…"));
  res_l->addWidget(res_browse);
  bf->addRow(QStringLiteral("计算结果目录"), res_row);
  results_root_edit_->setToolTip(QStringLiteral("计算输出保存在本机该目录下的时间戳子目录中。"));
  QObject::connect(res_browse, &QPushButton::clicked, this, &MainWindow::browseResultsRoot);
  paddle_mode_box_ = new QComboBox;
  paddle_mode_box_->addItem(QStringLiteral("刚体桨（默认）"), QStringLiteral("prescribed_rigid_rotation"));
  paddle_mode_box_->addItem(QStringLiteral("弹性桨（高级）"), QStringLiteral("elastic_driven"));
  paddle_mode_box_->setToolTip(
      QStringLiteral("机械搅拌默认刚体规定转动（Doc248 C2r）。\n"
                     "弹性 = FSI / 软 E 观察窗口，勿作生产长跑默认；勿标不锈钢证书。"));
  paddle_mode_label_ = new QLabel(QStringLiteral("桨模式"));
  bf->addRow(paddle_mode_label_, paddle_mode_box_);
  paddle_constitutive_box_ = new QComboBox;
  paddle_constitutive_box_->addItem(QStringLiteral("Neo-Hookean（默认）"), QStringLiteral("neo_hookean"));
  paddle_constitutive_box_->addItem(QStringLiteral("自定义本构（二次开发）"), QStringLiteral("custom"));
  paddle_constitutive_box_->setToolTip(
      QStringLiteral("仅弹性桨生效。\n"
                     "自定义：点「二次开发…」导出/导入模板并重编 stir_f0/f1，再选此项。"));
  paddle_constitutive_label_ = new QLabel(QStringLiteral("桨本构"));
  {
    auto *row = new QWidget;
    auto *hl = new QHBoxLayout(row);
    hl->setContentsMargins(0, 0, 0, 0);
    hl->addWidget(paddle_constitutive_box_, 1);
    auto *sd = new QPushButton(QStringLiteral("二次开发…"));
    sd->setToolTip(QStringLiteral("导出模板、导入 .h、在软件内重编搅拌求解器。"));
    connect(sd, &QPushButton::clicked, this, &MainWindow::openSecondaryDevDialog);
    hl->addWidget(sd);
    bf->addRow(paddle_constitutive_label_, row);
  }
  paddle_young_spin_ = new QDoubleSpinBox;
  paddle_young_spin_->setRange(1.0e6, 2.0e11);
  paddle_young_spin_->setDecimals(0);
  paddle_young_spin_->setSingleStep(1.0e7);
  paddle_young_spin_->setValue(2.0e8);
  paddle_young_spin_->setSuffix(QStringLiteral(" Pa"));
  paddle_young_spin_->setToolTip(
      QStringLiteral("仅弹性桨。默认 2e8 Pa（ASSUMED 软模量，便于演示变形、降低算崩风险）。\n"
                     "真实不锈钢约 2e11 Pa，长跑易亚步过小/崩坏，勿作证书材料。"));
  paddle_young_label_ = new QLabel(QStringLiteral("桨杨氏模量 E"));
  bf->addRow(paddle_young_label_, paddle_young_spin_);
  bf->addRow(QStringLiteral("转速"), rpm_spin_);
  bf->addRow(QStringLiteral("桨叶最低高度"), paddle_h_mm_);
  bf->addRow(QStringLiteral("启动斜坡 (转速升速时间)"), ramp_spin_);
  ramp_spin_->setToolTip(
      QStringLiteral("搅拌专用：角速度从 0 线性升到目标 rpm 的时间（omega ramp）。"
                     "避免桨叶瞬间全速造成数值冲击。自然对流工况忽略此项。"));
  connect(paddle_mode_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this](int) {
    validated_ok_ = false;
    prep_check_acked_ = false;
    run_check_acked_ = false;
    applyPaddleModeUi();
  });
  param_tabs_->addTab(basic, QStringLiteral("基本"));

  auto *mat = new QWidget;
  auto *mf = new QFormLayout(mat);
  sigma_spin_ = new QDoubleSpinBox;
  sigma_spin_->setRange(0.01, 1e6);
  sigma_spin_->setDecimals(2);
  sigma_spin_->setSuffix(QStringLiteral(" S/m"));
  sigma_spin_->setValue(16.0);
  mu_spin_ = new QDoubleSpinBox;
  mu_spin_->setRange(0.001, 1e5);
  mu_spin_->setDecimals(3);
  mu_spin_->setSuffix(QStringLiteral(" Pa·s"));
  mu_spin_->setValue(14.532);
  rho_spin_ = new QDoubleSpinBox;
  rho_spin_->setRange(100, 20000);
  rho_spin_->setDecimals(1);
  rho_spin_->setSuffix(QStringLiteral(" kg/m³"));
  rho_spin_->setValue(2700.0);
  cp_spin_ = new QDoubleSpinBox;
  cp_spin_->setRange(100, 5000);
  cp_spin_->setDecimals(1);
  cp_spin_->setSuffix(QStringLiteral(" J/(kg·K)"));
  cp_spin_->setValue(1150.0);
  k_spin_ = new QDoubleSpinBox;
  k_spin_->setRange(0.01, 200);
  k_spin_->setDecimals(3);
  k_spin_->setSuffix(QStringLiteral(" W/(m·K)"));
  k_spin_->setValue(4.0);
  beta_spin_ = new QDoubleSpinBox;
  beta_spin_->setRange(1e-8, 1e-2);
  beta_spin_->setDecimals(8);
  beta_spin_->setSuffix(QStringLiteral(" 1/K"));
  beta_spin_->setValue(1e-5);
  mf->addRow(QStringLiteral("密度 ρ"), rho_spin_);
  mf->addRow(QStringLiteral("比热容 cp"), cp_spin_);
  mf->addRow(QStringLiteral("导热系数 k"), k_spin_);
  mf->addRow(QStringLiteral("热膨胀 β"), beta_spin_);
  buoyancy_model_box_ = new QComboBox;
  buoyancy_model_box_->addItem(QStringLiteral("Boussinesq（默认）"), QStringLiteral("boussinesq"));
  buoyancy_model_box_->addItem(QStringLiteral("关闭浮力"), QStringLiteral("none"));
  buoyancy_model_box_->addItem(QStringLiteral("自定义浮力（二次开发）"), QStringLiteral("custom"));
  buoyancy_model_box_->setToolTip(
      QStringLiteral("自然对流 / NC 工况使用。\n"
                     "自定义：点「二次开发…」导出/导入模板并重编 nc_run，再选此项。"));
  {
    auto *row = new QWidget;
    auto *hl = new QHBoxLayout(row);
    hl->setContentsMargins(0, 0, 0, 0);
    hl->addWidget(buoyancy_model_box_, 1);
    auto *sd = new QPushButton(QStringLiteral("二次开发…"));
    sd->setToolTip(QStringLiteral("导出模板、导入 .h、在软件内重编自然对流求解器。"));
    connect(sd, &QPushButton::clicked, this, &MainWindow::openSecondaryDevDialog);
    hl->addWidget(sd);
    mf->addRow(QStringLiteral("浮力模型"), row);
  }

  sigma_model_ = new QComboBox;
  sigma_model_->addItem(QStringLiteral("常数值"), QStringLiteral("constant"));
  sigma_model_->addItem(QStringLiteral("CSV 表"), QStringLiteral("csv"));
  sigma_csv_edit_ = new QLineEdit;
  sigma_csv_edit_->setReadOnly(true);
  sigma_csv_edit_->setPlaceholderText(QStringLiteral("未导入；列建议 T_K, sigma_S_m"));
  auto *sigma_csv_btn = new QPushButton(QStringLiteral("导入 CSV…"));
  auto *sigma_csv_clear = new QPushButton(QStringLiteral("清除"));
  auto *sigma_csv_row = new QWidget;
  auto *sigma_csv_l = new QHBoxLayout(sigma_csv_row);
  sigma_csv_l->setContentsMargins(0, 0, 0, 0);
  sigma_csv_l->addWidget(sigma_csv_edit_, 1);
  sigma_csv_l->addWidget(sigma_csv_btn);
  sigma_csv_l->addWidget(sigma_csv_clear);
  mf->addRow(QStringLiteral("电导率模型"), sigma_model_);
  mf->addRow(QStringLiteral("电导率 σ"), sigma_spin_);
  mf->addRow(QStringLiteral("σ(T) 数据表"), sigma_csv_row);

  mu_model_ = new QComboBox;
  mu_model_->addItem(QStringLiteral("常数值"), QStringLiteral("constant"));
  mu_model_->addItem(QStringLiteral("冻结在参考温度"), QStringLiteral("frozen_at_reference_T"));
  mu_model_->addItem(QStringLiteral("CSV 表"), QStringLiteral("csv"));
  mu_csv_edit_ = new QLineEdit;
  mu_csv_edit_->setReadOnly(true);
  mu_csv_edit_->setPlaceholderText(QStringLiteral("未导入；列建议 T_K, mu_Pa_s"));
  auto *mu_csv_btn = new QPushButton(QStringLiteral("导入 CSV…"));
  auto *mu_csv_clear = new QPushButton(QStringLiteral("清除"));
  auto *mu_csv_row = new QWidget;
  auto *mu_csv_l = new QHBoxLayout(mu_csv_row);
  mu_csv_l->setContentsMargins(0, 0, 0, 0);
  mu_csv_l->addWidget(mu_csv_edit_, 1);
  mu_csv_l->addWidget(mu_csv_btn);
  mu_csv_l->addWidget(mu_csv_clear);
  mf->addRow(QStringLiteral("粘度模型"), mu_model_);
  mf->addRow(QStringLiteral("粘度 μ"), mu_spin_);
  mf->addRow(QStringLiteral("μ(T) 数据表"), mu_csv_row);

  auto syncMatModels = [this, sigma_csv_btn, sigma_csv_clear, mu_csv_btn, mu_csv_clear] {
    const QString sm = sigma_model_ ? sigma_model_->currentData().toString() : QStringLiteral("constant");
    const bool sigma_csv = (sm == QStringLiteral("csv"));
    if (sigma_spin_) sigma_spin_->setEnabled(!sigma_csv);
    if (sigma_csv_edit_) sigma_csv_edit_->setEnabled(sigma_csv);
    if (sigma_csv_btn) sigma_csv_btn->setEnabled(sigma_csv);
    if (sigma_csv_clear) sigma_csv_clear->setEnabled(sigma_csv);
    const QString mm = mu_model_ ? mu_model_->currentData().toString() : QStringLiteral("constant");
    const bool mu_csv = (mm == QStringLiteral("csv"));
    if (mu_spin_) mu_spin_->setEnabled(!mu_csv);
    if (mu_csv_edit_) mu_csv_edit_->setEnabled(mu_csv);
    if (mu_csv_btn) mu_csv_btn->setEnabled(mu_csv);
    if (mu_csv_clear) mu_csv_clear->setEnabled(mu_csv);
  };
  auto importCsv = [this](QLineEdit *edit, const QString &stem, const QString &title) -> bool {
    if (!edit) return false;
    const QString start = QDir::homePath();
    const QString src = QFileDialog::getOpenFileName(
        this, title, start, QStringLiteral("CSV 文件 (*.csv);;所有文件 (*)"));
    if (src.isEmpty()) return false;
    QString dest_rel = src;
    QString dest_abs = src;
    if (!project_.projectDir().isEmpty()) {
      const QString assets = QDir(project_.projectDir()).filePath(QStringLiteral("assets"));
      QDir().mkpath(assets);
      const QString fname = QStringLiteral("%1_%2.csv")
                                .arg(stem, QDateTime::currentDateTime().toString(QStringLiteral("yyyyMMdd_HHmmss")));
      dest_abs = QDir(assets).filePath(fname);
      if (QFile::exists(dest_abs)) QFile::remove(dest_abs);
      if (QFile::copy(src, dest_abs))
        dest_rel = QStringLiteral("assets/%1").arg(fname);
      else {
        dest_abs = src;
        dest_rel = src;
      }
    }
    edit->setText(dest_rel);
    edit->setToolTip(QStringLiteral("本机文件: %1").arg(dest_abs));
    statusBar()->showMessage(QStringLiteral("已从本机导入: %1").arg(QFileInfo(src).fileName()), 6000);
    return true;
  };
  connect(sigma_model_, QOverload<int>::of(&QComboBox::currentIndexChanged), this,
          [syncMatModels](int) { syncMatModels(); });
  connect(mu_model_, QOverload<int>::of(&QComboBox::currentIndexChanged), this,
          [syncMatModels](int) { syncMatModels(); });
  // 用户主动选「CSV 表」时立刻弹出本机文件对话框（activated 不会在程序 setCurrentIndex 时触发）
  connect(sigma_model_, QOverload<int>::of(&QComboBox::activated), this, [this, importCsv, syncMatModels](int) {
    syncMatModels();
    if (!sigma_model_ || sigma_model_->currentData().toString() != QStringLiteral("csv")) return;
    if (sigma_csv_edit_ && !sigma_csv_edit_->text().trimmed().isEmpty()) return;
    statusBar()->showMessage(QStringLiteral("请选择本机电导率 CSV 文件…"), 3000);
    if (!importCsv(sigma_csv_edit_, QStringLiteral("sigma_T"),
                   QStringLiteral("选择电导率 σ(T) CSV（本机磁盘）"))) {
      // 取消则退回常数值，避免停在空 CSV
      const int i = sigma_model_->findData(QStringLiteral("constant"));
      if (i >= 0) sigma_model_->setCurrentIndex(i);
      syncMatModels();
    }
  });
  connect(mu_model_, QOverload<int>::of(&QComboBox::activated), this, [this, importCsv, syncMatModels](int) {
    syncMatModels();
    if (!mu_model_ || mu_model_->currentData().toString() != QStringLiteral("csv")) return;
    if (mu_csv_edit_ && !mu_csv_edit_->text().trimmed().isEmpty()) return;
    statusBar()->showMessage(QStringLiteral("请选择本机粘度 CSV 文件…"), 3000);
    if (!importCsv(mu_csv_edit_, QStringLiteral("mu_T"), QStringLiteral("选择粘度 μ(T) CSV（本机磁盘）"))) {
      const int i = mu_model_->findData(QStringLiteral("constant"));
      if (i >= 0) mu_model_->setCurrentIndex(i);
      syncMatModels();
    }
  });
  connect(sigma_csv_btn, &QPushButton::clicked, this, [this, importCsv] {
    importCsv(sigma_csv_edit_, QStringLiteral("sigma_T"), QStringLiteral("选择电导率 σ(T) CSV（本机磁盘）"));
  });
  connect(mu_csv_btn, &QPushButton::clicked, this, [this, importCsv] {
    importCsv(mu_csv_edit_, QStringLiteral("mu_T"), QStringLiteral("选择粘度 μ(T) CSV（本机磁盘）"));
  });
  connect(sigma_csv_clear, &QPushButton::clicked, this, [this] {
    if (sigma_csv_edit_) {
      sigma_csv_edit_->clear();
      sigma_csv_edit_->setToolTip(QString());
    }
  });
  connect(mu_csv_clear, &QPushButton::clicked, this, [this] {
    if (mu_csv_edit_) {
      mu_csv_edit_->clear();
      mu_csv_edit_->setToolTip(QString());
    }
  });
  syncMatModels();
  param_tabs_->addTab(mat, QStringLiteral("材料"));

  auto *geo = new QWidget;
  auto *gf = new QFormLayout(geo);
  crucible_mode_ = new QComboBox;
  crucible_mode_->addItem(QStringLiteral("导入 STL (壳体)"), QStringLiteral("import_stl"));
  crucible_mode_->addItem(QStringLiteral("参数化圆柱"), QStringLiteral("parametric_cylinder"));
  id_mm_ = new QDoubleSpinBox;
  id_mm_->setRange(100, 500);  // 产品约 283 mm；勿用 50 mm 作下限（易误存成 0.05 m）
  id_mm_->setDecimals(1);
  id_mm_->setSuffix(QStringLiteral(" mm"));
  id_mm_->setValue(283.0);
  id_mm_->setToolTip(QStringLiteral("熔体内径（米制写入 case）。冷坩埚约 283 mm。"));
  gf->addRow(QStringLiteral("坩埚几何"), crucible_mode_);
  gf->addRow(QStringLiteral("坩埚内径"), id_mm_);
  display_dp_coil_mm_ = new QDoubleSpinBox;
  display_dp_coil_mm_->setRange(0.3, 20);
  display_dp_coil_mm_->setDecimals(2);
  display_dp_coil_mm_->setSuffix(QStringLiteral(" mm"));
  display_dp_cooling_mm_ = new QDoubleSpinBox;
  display_dp_cooling_mm_->setRange(0.3, 20);
  display_dp_cooling_mm_->setDecimals(2);
  display_dp_cooling_mm_->setSuffix(QStringLiteral(" mm"));
  gf->addRow(QStringLiteral("线圈粒子间距"), display_dp_coil_mm_);
  display_dp_coil_mm_->setToolTip(QStringLiteral("感应线圈粒子采样间距。壁薄时用更小值。"));
  gf->addRow(QStringLiteral("水冷壁粒子间距"), display_dp_cooling_mm_);
  display_dp_cooling_mm_->setToolTip(QStringLiteral("水冷壁粒子采样间距。"));

  clamp_top_mm_ = new QDoubleSpinBox;
  clamp_top_mm_->setRange(0, 200);
  clamp_top_mm_->setDecimals(1);
  clamp_top_mm_->setSuffix(QStringLiteral(" mm"));
  clamp_top_mm_->setToolTip(QStringLiteral("搅拌：桨轴顶部约束带高度（clamp_top_band）。"));
  gf->addRow(QStringLiteral("桨顶约束带高度"), clamp_top_mm_);

  auto_place_tc_ = new QCheckBox(QStringLiteral("自动布置热电偶（推荐）"));
  auto_place_tc_->setChecked(true);
  auto_place_tc_->setToolTip(
      QStringLiteral("无桨：坩埚中心。有桨：与桨共面（默认 x–z，y=0），径向取中心到内壁中点。\n"
                     "底部默认在液面以下「浸入深度」（12 cm）。"));
  gf->addRow(auto_place_tc_);
  tc_immerse_mm_ = new QDoubleSpinBox;
  tc_immerse_mm_->setRange(1, 500);
  tc_immerse_mm_->setDecimals(1);
  tc_immerse_mm_->setValue(120.0);
  tc_immerse_mm_->setSuffix(QStringLiteral(" mm"));
  tc_immerse_mm_->setToolTip(QStringLiteral("热电偶底部距液面的深度（插入熔体深度）。默认 120 mm。"));
  gf->addRow(QStringLiteral("热电偶浸入深度"), tc_immerse_mm_);

  auto mk_mm = [](QDoubleSpinBox **slot) {
    auto *s = new QDoubleSpinBox;
    s->setRange(-500, 500);
    s->setDecimals(1);
    s->setSuffix(QStringLiteral(" mm"));
    *slot = s;
    return s;
  };
  auto mark_manual_tc = [this] {
    if (auto_place_tc_) {
      auto_place_tc_->blockSignals(true);
      auto_place_tc_->setChecked(false);
      auto_place_tc_->blockSignals(false);
    }
    validated_ok_ = false;
    applyGeometryOffsetsToView();
  };
  auto mark_paddle = [this] {
    validated_ok_ = false;
    applyGeometryOffsetsToView();
  };

  gf->addRow(QStringLiteral("热电偶 X"), makeAxisNudgeRow(mk_mm(&tc_x_mm_), 1.0, this, mark_manual_tc));
  gf->addRow(QStringLiteral("热电偶 Y"), makeAxisNudgeRow(mk_mm(&tc_y_mm_), 1.0, this, mark_manual_tc));
  gf->addRow(QStringLiteral("热电偶底高度 Z"),
             makeAxisNudgeRow(mk_mm(&tc_z_mm_), 1.0, this, mark_manual_tc));
  gf->addRow(QStringLiteral("搅拌桨 X"), makeAxisNudgeRow(mk_mm(&paddle_x_mm_), 1.0, this, mark_paddle));
  gf->addRow(QStringLiteral("搅拌桨 Y"), makeAxisNudgeRow(mk_mm(&paddle_y_mm_), 1.0, this, mark_paddle));
  gf->addRow(QStringLiteral("搅拌桨 Z"), makeAxisNudgeRow(mk_mm(&paddle_z_mm_), 1.0, this, mark_paddle));

  auto reapply_tc = [this] {
    applyParamsToProject();
    project_.applyDefaultThermocouplePlacement();
    refreshGeometryOffsetSpinsFromProject();
    applyGeometryOffsetsToView();
  };
  connect(auto_place_tc_, &QCheckBox::toggled, this, [reapply_tc](bool on) {
    if (on) reapply_tc();
  });
  connect(tc_immerse_mm_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this, reapply_tc](double) {
    if (auto_place_tc_ && auto_place_tc_->isChecked()) reapply_tc();
  });
  connect(id_mm_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this, reapply_tc](double) {
    if (auto_place_tc_ && auto_place_tc_->isChecked()) reapply_tc();
  });
  connect(melt_mm_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this, reapply_tc](double) {
    if (auto_place_tc_ && auto_place_tc_->isChecked()) reapply_tc();
  });

  auto *gnote = new QLabel(QStringLiteral(
      "坐标系：中心 (0,0)，轴向 +Z。\n"
      "热电偶底部默认在液面下 12 cm（浸入深度）；Z 为底部绝对高度。\n"
      "机械搅拌：桨轴偏心约 X=−67 mm；桨叶最低约 180 mm（产品 CAD）。\n"
      "液位须高于桨底（默认 230 mm）才能浸没桨叶；数值壁带沿口防溅。\n"
      "产品桨 CAD 轴杆长于坩埚壳体属正常（电机轴段高出坩埚）。\n"
      "熔体粒子按内径参数圆柱生成；壳体/线圈/水冷壁用产品 STL。\n"
      "选「参数化圆柱」再「生成粒子」才按新直径造熔体。"));
  gnote->setWordWrap(true);
  gf->addRow(gnote);
  param_tabs_->addTab(geo, QStringLiteral("几何"));

  auto *adv = new QWidget;
  auto *af = new QFormLayout(adv);
  relax_spin_ = new QSpinBox;
  relax_spin_->setRange(1, 100000);
  vtp_every_spin_ = new QSpinBox;
  vtp_every_spin_->setRange(1, 100000);
  hydro_spin_ = new QDoubleSpinBox;
  hydro_spin_->setRange(0, 10);
  hydro_spin_->setDecimals(4);
  hydro_spin_->setSuffix(QStringLiteral(" s"));
  hydro_spin_->setValue(0.05);  // Doc245/client default ceiling
  af->addRow(QStringLiteral("松弛步数"), relax_spin_);
  af->addRow(QStringLiteral("前处理松弛 VTP 间隔（步）【仅前处理】"), vtp_every_spin_);
  vtp_every_spin_->setToolTip(
      QStringLiteral("【仅前处理】生成粒子 / 松弛时每隔多少步写一次中间 VTP（relax_vtp_every）。\n"
                     "不是后处理结果帧数，填 20 不会得到 20 个计算结果帧。\n"
                     "结果帧请到基本页调「后处理帧间隔」（秒），帧数≈时长÷间隔。"));
  af->addRow(QStringLiteral("静水沉降最大时长"), hydro_spin_);
  hydro_spin_->setToolTip(
      QStringLiteral("沉降物理时间上限（默认 0.05 s）。正常靠下方 U_quiet 提前结束，很少跑满。\n"
                     "填 0 时运行层仍按 0.05 s。不是「净水」过滤。"));
  hydro_u_quiet_spin_ = new QDoubleSpinBox;
  hydro_u_quiet_spin_->setRange(0, 1);
  hydro_u_quiet_spin_->setDecimals(5);
  hydro_u_quiet_spin_->setSingleStep(0.001);
  hydro_u_quiet_spin_->setSuffix(QStringLiteral(" m/s"));
  hydro_u_quiet_spin_->setValue(0.005);  // default: velocity-based exit on
  hydro_u_quiet_spin_->setToolTip(
      QStringLiteral("默认 0.005 m/s：U_max 连续低于该值则结束沉降（推荐，一般不用改）。\n"
                     "填 0 才关闭速度判据、改回纯时间上限。"));
  af->addRow(QStringLiteral("沉降 U_quiet（速度安静）"), hydro_u_quiet_spin_);
  hydro_quiet_steps_spin_ = new QSpinBox;
  hydro_quiet_steps_spin_->setRange(1, 100000);
  hydro_quiet_steps_spin_->setValue(20);
  hydro_quiet_steps_spin_->setToolTip(QStringLiteral("默认 20：U_max 连续低于 U_quiet 的 advection 步数。一般不用改。"));
  af->addRow(QStringLiteral("沉降安静连续步数"), hydro_quiet_steps_spin_);
  hydro_min_time_spin_ = new QDoubleSpinBox;
  hydro_min_time_spin_->setRange(0, 10);
  hydro_min_time_spin_->setDecimals(4);
  hydro_min_time_spin_->setSuffix(QStringLiteral(" s"));
  hydro_min_time_spin_->setValue(0.01);
  hydro_min_time_spin_->setToolTip(QStringLiteral("默认 0.01 s：最短沉降，避免第一步误触发。一般不用改。"));
  af->addRow(QStringLiteral("沉降最短时间"), hydro_min_time_spin_);
  write_checkpoints_box_ = new QCheckBox(QStringLiteral("计算中写入断点（中断后可续算）"));
  write_checkpoints_box_->setChecked(true);
  write_checkpoints_box_->setToolTip(
      QStringLiteral("自然对流（有功率/EM）/ 刚体机械搅拌：按间隔写 Restart_*.xml。\n"
                     "NC → 本次 runs/<时间戳>/restart/；搅拌 → runs/…/solver_out/restart/。\n"
                     "专项算例无效。前处理「生成粒子」的 Reload.xml ≠ 断点 Restart。"));
  af->addRow(write_checkpoints_box_);
  checkpoint_interval_spin_ = new QDoubleSpinBox;
  checkpoint_interval_spin_->setRange(0.1, 100000);
  checkpoint_interval_spin_->setDecimals(2);
  checkpoint_interval_spin_->setSuffix(QStringLiteral(" s"));
  checkpoint_interval_spin_->setValue(2.0);
  checkpoint_interval_spin_->setToolTip(
      QStringLiteral("每隔多少物理时间写一次 Restart（不是墙钟秒、也不是「每 N 步」）。\n"
                     "例：间隔 0.3 s → 流体物理时间 t≥0.3 后才会出现第一份 Restart。\n"
                     "静水沉降阶段一般还不写断点；请看日志 "
                     "`[ophelie][restart][checkpoint] wrote Restart step=`。\n"
                     "续算用下方「选择已有断点」。"));
  af->addRow(QStringLiteral("断点间隔（物理时间）"), checkpoint_interval_spin_);
  restart_step_spin_ = new QSpinBox;
  restart_step_spin_->setRange(0, 2000000000);
  restart_step_spin_->setValue(0);
  restart_step_spin_->setToolTip(
      QStringLiteral("0 = 从头新算。\n"
                     "推荐：点右侧「选择已有断点…」从磁盘列表里选，勿手抄日志。\n"
                     "也可手填日志 `wrote Restart step=N` 的 N。"));
  pick_checkpoint_btn_ = new QPushButton(QStringLiteral("选择已有断点…"));
  pick_checkpoint_btn_->setToolTip(
      QStringLiteral("扫描本项目 runs/ 下已保存的 Restart_*.xml，列表显示步号与物理时间，选中后自动填入续算步号。"));
  connect(pick_checkpoint_btn_, &QPushButton::clicked, this, &MainWindow::pickExistingCheckpoint);
  {
    auto *row = new QWidget;
    auto *hl = new QHBoxLayout(row);
    hl->setContentsMargins(0, 0, 0, 0);
    hl->addWidget(restart_step_spin_, 1);
    hl->addWidget(pick_checkpoint_btn_);
    af->addRow(QStringLiteral("续算步号（0=新算）"), row);
  }
  auto *adv_note = new QLabel(
      QStringLiteral("静水沉降：默认已按速度安静（U_quiet=0.005）自动结束，上面几项一般不用改。\n"
                     "断点：用「断点间隔（物理时间）」控制多久存一次；用「选择已有断点」查看可选 step。\n"
                     "成功续算日志会出现 `[ophelie][restart] active t=…`（不应从 t=0 再起）。"));
  adv_note->setWordWrap(true);
  af->addRow(adv_note);
  pwd_btn_ = new QPushButton(QStringLiteral("账号与权限…"));
  pwd_btn_->setToolTip(
      QStringLiteral("未启用登录时可创建管理员；启用后管理员可管理用户，普通用户只能改自己的密码。\n"
                     "账号仅存本机，不会打进安装包。"));
  af->addRow(QStringLiteral("账号与权限"), pwd_btn_);
  connect(pwd_btn_, &QPushButton::clicked, this, &MainWindow::changeAccessPassword);
  {
    auto *sd_btn = new QPushButton(QStringLiteral("二次开发（浮力/本构）…"));
    sd_btn->setToolTip(
        QStringLiteral("甲方在软件内：导出官方模板 → 改 CLIENT 区 → 导入 → 重编 nc_run/stir → "
                       "工况选「自定义」。不是后台手工改源码。"));
    connect(sd_btn, &QPushButton::clicked, this, &MainWindow::openSecondaryDevDialog);
    af->addRow(QStringLiteral("二次开发"), sd_btn);
  }
  param_tabs_->addTab(adv, QStringLiteral("高级"));
  lay->addWidget(param_tabs_);

  auto *btns = new QHBoxLayout;
  auto *check = new QPushButton(QStringLiteral("检查输入"));
  check->setToolTip(QStringLiteral("校验前处理相关设置，并弹出前处理信息汇总。"));
  auto *save = new QPushButton(QStringLiteral("保存配置"));
  btns->addWidget(check);
  btns->addWidget(save);
  lay->addLayout(btns);
  connect(check, &QPushButton::clicked, this, &MainWindow::validateProject);
  connect(save, &QPushButton::clicked, this, &MainWindow::saveConfig);

  project_info_ = new QPlainTextEdit;
  project_info_->setReadOnly(true);
  project_info_->setMinimumHeight(80);
  project_info_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
  lay->addWidget(new QLabel(QStringLiteral("项目信息")), 0);
  lay->addWidget(project_info_, 1);

  connect(id_mm_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double) {
    validated_ok_ = false;
    updateMeltPreviewBanner();
  });
  connect(melt_mm_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double) {
    validated_ok_ = false;
    updateMeltPreviewBanner();
  });
  for (auto *w : std::initializer_list<QDoubleSpinBox *>{dp_mm_, end_spin_, out_int_spin_, hydro_spin_, hydro_u_quiet_spin_,
                                                         hydro_min_time_spin_, power_kw_, rpm_spin_, paddle_h_mm_, t0_spin_,
                                                         rho_spin_, mu_spin_, display_dp_coil_mm_, display_dp_cooling_mm_}) {
    if (w)
      connect(w, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double) {
        validated_ok_ = false; prep_check_acked_ = false; run_check_acked_ = false;
      });
  }
  if (relax_spin_) connect(relax_spin_, QOverload<int>::of(&QSpinBox::valueChanged), this, [this](int) { validated_ok_ = false; });
  if (hydro_quiet_steps_spin_)
    connect(hydro_quiet_steps_spin_, QOverload<int>::of(&QSpinBox::valueChanged), this, [this](int) {
      validated_ok_ = false;
      prep_check_acked_ = false;
      run_check_acked_ = false;
    });
  if (heat_mode_)
    connect(heat_mode_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this](int) {
      validated_ok_ = false;
      prep_check_acked_ = false;
      run_check_acked_ = false;
      {
        const QString hm = heat_mode_->currentData().toString();
        if (hm == QStringLiteral("spatial_frozen_q") || hm == QStringLiteral("fixed_absorbed_power"))
          applyElectromagneticHeatingDefaults();
      }
      applyHeatingModeUi();
    });
  applyHeatingModeUi();
  applyPaddleModeUi();
}

QWidget *MainWindow::buildPrePage() {
  auto *page = new QWidget;
  pre_split_ = new QSplitter;
  auto *root = new QHBoxLayout(page);
  root->setContentsMargins(0, 0, 0, 0);
  root->addWidget(pre_split_);

  // Left
  auto *left = new QWidget;
  auto *ll = new QVBoxLayout(left);
  auto *asm_box = new QGroupBox(QStringLiteral("装配与粒子"));
  auto *al = new QVBoxLayout(asm_box);
  stir_box_ = new QCheckBox(QStringLiteral("启用机械搅拌"));
  stir_box_->setToolTip(QStringLiteral("仅机械搅拌算例显示。可关闭以按无桨工况运行（允许）。"));
  al->addWidget(stir_box_);
  prep_hint_ = new QTextEdit;
  prep_hint_->setReadOnly(true);
  prep_hint_->setMinimumHeight(120);
  prep_hint_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
  al->addWidget(prep_hint_, 1);

  al->addWidget(new QLabel(QStringLiteral("勾选生成粒子的求解体")));
  body_gen_tree_ = new QTreeWidget;
  body_gen_tree_->setHeaderLabels({QStringLiteral("生成"), QStringLiteral("说明")});
  body_gen_tree_->setRootIsDecorated(false);
  body_gen_tree_->setMinimumHeight(100);
  al->addWidget(body_gen_tree_);

  auto *imp = new QPushButton(QStringLiteral("导入几何…"));
  imp->setToolTip(QStringLiteral("导入 STL，或 STEP/IGES（后台转换为内部 STL）"));
  auto *gen = new QPushButton(QStringLiteral("生成粒子"));
  gen->setStyleSheet(QStringLiteral("QPushButton{background:#1f6f6a;color:white;padding:6px;}"));
  auto *imp_p = new QPushButton(QStringLiteral("导入已有粒子…"));
  auto *openp = new QPushButton(QStringLiteral("打开其他 case.json…"));
  openp->setToolTip(QStringLiteral("打开非内置示例的项目目录中的 case.json（自带 STL/参数）"));
  auto *clr_p = new QPushButton(QStringLiteral("清除当前粒子分布"));
  clr_p->setToolTip(QStringLiteral("清空视窗中的粒子显示；重新「生成粒子」后才会再显示。用于确认当前看到的是新生成结果。"));
  auto *clr = new QPushButton(QStringLiteral("清除三维对象"));
  al->addWidget(imp);
  al->addWidget(gen);
  al->addWidget(clr_p);
  al->addWidget(imp_p);
  al->addWidget(openp);
  al->addWidget(clr);
  particle_info_ = new QLabel(QStringLiteral("粒子: 未加载"));
  particle_info_->setWordWrap(true);
  al->addWidget(particle_info_);
  ll->addWidget(asm_box, 1);
  left->setMinimumWidth(240);
  left->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Expanding);
  pre_split_->addWidget(left);

  // Center: view + prepare monitor
  auto *center = new QWidget;
  auto *cl = new QVBoxLayout(center);
  cl->setContentsMargins(0, 0, 0, 0);
  auto *center_split = new QSplitter(Qt::Vertical);
  center_split->addWidget(buildViewControls());
  auto *prep_box = new QGroupBox(QStringLiteral("粒子生成进度（松弛伪时间步）"));
  auto *prep_l = new QVBoxLayout(prep_box);
  prep_log_ = new QPlainTextEdit;
  prep_log_->setReadOnly(true);
  prep_log_->setPlaceholderText(
      QStringLiteral("生成粒子时显示 relax 伪时间步，例如: step 20 / 1000 …"));
  prep_log_->setMinimumHeight(120);
  prep_l->addWidget(prep_log_);
  center_split->addWidget(prep_box);
  center_split->setStretchFactor(0, 3);
  center_split->setStretchFactor(1, 1);
  cl->addWidget(center_split);
  pre_split_->addWidget(center);

  auto *right = new QWidget;
  right->setMinimumWidth(280);
  buildParamPanel(right);
  auto *right_scroll = new QScrollArea;
  right_scroll->setWidget(right);
  right_scroll->setWidgetResizable(true);
  right_scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
  right_scroll->setVerticalScrollBarPolicy(Qt::ScrollBarAsNeeded);
  right_scroll->setMinimumWidth(300);
  right_scroll->setFrameShape(QFrame::NoFrame);
  pre_split_->addWidget(right_scroll);
  pre_split_->setStretchFactor(0, 2);
  pre_split_->setStretchFactor(1, 5);
  pre_split_->setStretchFactor(2, 3);
  pre_split_->setChildrenCollapsible(false);

  connect(stir_box_, &QCheckBox::toggled, this, [this](bool on) {
    applyParamsToProject();
    project_.setStirringEnabled(on);
    if (project_.autoPlaceThermocouple()) project_.applyDefaultThermocouplePlacement();
    rpm_spin_->setEnabled(on);
    refreshUiFromProject();
    reloadAssemblyView();
    if (on && project_.roleStl(QStringLiteral("paddle")).isEmpty()) {
      QMessageBox::warning(this, QStringLiteral("缺桨"), QStringLiteral("启用搅拌但缺少桨 STL。"));
    }
  });
  connect(imp, &QPushButton::clicked, this, &MainWindow::importStlForSelected);
  connect(gen, &QPushButton::clicked, this, &MainWindow::prepareParticles);
  connect(imp_p, &QPushButton::clicked, this, &MainWindow::importExistingParticles);
  connect(openp, &QPushButton::clicked, this, &MainWindow::openCustomProject);
  connect(clr, &QPushButton::clicked, this, &MainWindow::clearScene);
  connect(clr_p, &QPushButton::clicked, this, &MainWindow::clearDisplayedParticles);
  return page;
}

QWidget *MainWindow::buildRunPage() {
  auto *page = new QWidget;
  auto *lay = new QVBoxLayout(page);

  auto *bar = new QHBoxLayout;
  run_backend_box_ = new QComboBox;
  run_backend_box_->addItem(QStringLiteral("GPU"), QStringLiteral("nvidia_sycl_gpu"));
  run_backend_box_->addItem(QStringLiteral("CPU"), QStringLiteral("sycl_cpu"));
  run_backend_box_->hide();
  auto *check = new QPushButton(QStringLiteral("检查输入"));
  check->setToolTip(QStringLiteral("校验当前算例设置，并弹出全部参数汇总。通过后可开始计算。"));
  auto *start = new QPushButton(QStringLiteral("开始计算"));
  start->setStyleSheet(QStringLiteral("QPushButton{background:#2e7d32;color:white;padding:8px 16px;}"));
  auto *stop = new QPushButton(QStringLiteral("停止"));
  auto *clear_m = new QPushButton(QStringLiteral("清空时间步/日志/监控"));
  bar->addWidget(check);
  bar->addWidget(start);
  bar->addWidget(stop);
  bar->addWidget(clear_m);
  run_status_ = new QLabel(QStringLiteral("(空闲)"));
  bar->addWidget(run_status_, 1);
  lay->addLayout(bar);
  auto *resume_hint = new QLabel(
      QStringLiteral("【断点续算】Reload（生成粒子）≠ Restart（计算中断点）。\n"
                     "① 高级页勾选「写入断点」并设「断点间隔（物理时间）」→ ② 计算/停止 → "
                     "③「选择已有断点…」点选一步（或手填 step）→ ④ 再「开始计算」。\n"
                     "软件会自动从旧 runs/ 拷贝 Restart。若仍从 t=0 起步，说明未选中有效断点。"
                     "仅自然对流(有功率) / 刚体搅拌。"));
  resume_hint->setWordWrap(true);
  resume_hint->setStyleSheet(QStringLiteral("color:#333;background:#fff8e1;padding:6px;border:1px solid #ffe082;"));
  lay->addWidget(resume_hint);

  run_split_ = new QSplitter(Qt::Vertical);
  auto *view_wrap = new QWidget;
  auto *view_lay = new QVBoxLayout(view_wrap);
  view_lay->setContentsMargins(0, 0, 0, 0);
  view_lay->setSpacing(4);
  view_run_ = new VtkViewWidget;
  view_run_->setMinimumHeight(280);
  view_lay->addWidget(view_run_, 1);
  auto *live = new QHBoxLayout;
  live_t_ = new QLabel(QStringLiteral("t: —"));
  live_n_ = new QLabel(QStringLiteral("N: —"));
  live_dt_ = new QLabel(QStringLiteral("dt: —"));
  live_umax_ = new QLabel(QStringLiteral("U_max: —"));
  live_wall_ = new QLabel(QStringLiteral("wall: —"));
  live_res_ = new QLabel(QStringLiteral("res: —"));
  for (auto *w : {live_t_, live_n_, live_dt_, live_umax_, live_wall_, live_res_}) {
    w->setStyleSheet(QStringLiteral("color:#333;padding:2px 6px;background:#f0f0f0;border-radius:3px;"));
    live->addWidget(w);
  }
  live->addStretch();
  view_lay->addLayout(live);
  run_split_->addWidget(view_wrap);

  monitor_tabs_ = new QTabWidget;
  auto *ts = new QWidget;
  auto *tsl = new QVBoxLayout(ts);
  timestep_console_ = new QPlainTextEdit;
  timestep_console_->setReadOnly(true);
  timestep_console_->setMaximumBlockCount(500);
  timestep_table_ = new QTableWidget(0, 9);
  timestep_table_->setHorizontalHeaderLabels(
      {QStringLiteral("#"), QStringLiteral("阶段"), QStringLiteral("t"), QStringLiteral("N"), QStringLiteral("U_max"),
       QStringLiteral("T_mean"), QStringLiteral("dT"), QStringLiteral("residual"), QStringLiteral("wall")});
  timestep_table_->horizontalHeader()->setStretchLastSection(true);
  tsl->addWidget(timestep_console_, 1);
  tsl->addWidget(timestep_table_, 1);
  monitor_tabs_->addTab(ts, QStringLiteral("时间步"));

  auto *mon = new QWidget;
  auto *ml = new QVBoxLayout(mon);
  auto *mrow = new QHBoxLayout;
  mrow->addWidget(new QLabel(QStringLiteral("曲线")));
  monitor_series_box_ = new QComboBox;
  monitor_series_box_->addItem(QStringLiteral("U_max"), QStringLiteral("U_max"));
  monitor_series_box_->addItem(QStringLiteral("T_mean"), QStringLiteral("T_mean"));
  monitor_series_box_->addItem(QStringLiteral("dT"), QStringLiteral("dT"));
  monitor_series_box_->addItem(QStringLiteral("residual"), QStringLiteral("residual"));
  monitor_series_box_->addItem(QStringLiteral("Qmax"), QStringLiteral("Qmax"));
  monitor_series_box_->addItem(QStringLiteral("err_Qmax"), QStringLiteral("err_Qmax"));
  monitor_series_box_->setItemData(
      3,
      QStringLiteral("来自求解器 stage4.1 日志字段 residual=…（能量/约束诊断残差，可正可负；"
                     "不是经典连续性残差 residual_rel）。"),
      Qt::ToolTipRole);
  mrow->addWidget(monitor_series_box_, 1);
  ml->addLayout(mrow);
  monitor_plot_ = new MonitorPlotWidget;
  monitor_plot_->setSeriesNames({QStringLiteral("U_max"), QStringLiteral("T_mean"), QStringLiteral("dT"),
                                 QStringLiteral("residual"), QStringLiteral("Qmax"), QStringLiteral("err_Qmax")});
  monitor_plot_->setActiveSeries(QStringLiteral("U_max"));
  ml->addWidget(monitor_plot_, 3);
  monitor_text_ = new QPlainTextEdit;
  monitor_text_->setReadOnly(true);
  monitor_text_->setMaximumBlockCount(200);
  monitor_text_->setPlaceholderText(QStringLiteral("监控数值摘录 / CSV 摘要"));
  ml->addWidget(monitor_text_, 1);
  monitor_tabs_->addTab(mon, QStringLiteral("监控"));

  log_text_ = new QPlainTextEdit;
  log_text_->setReadOnly(true);
  monitor_tabs_->addTab(log_text_, QStringLiteral("日志"));
  run_split_->addWidget(monitor_tabs_);
  run_split_->setStretchFactor(0, 5);
  run_split_->setStretchFactor(1, 2);
  run_split_->setSizes({640, 220});
  lay->addWidget(run_split_, 1);

  connect(check, &QPushButton::clicked, this, &MainWindow::validateForRun);
  connect(start, &QPushButton::clicked, this, &MainWindow::runSolver);
  connect(stop, &QPushButton::clicked, this, &MainWindow::stopSolver);
  connect(clear_m, &QPushButton::clicked, this, &MainWindow::clearRunMonitors);
  connect(monitor_series_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this,
          &MainWindow::onMonitorSeriesChanged);
  return page;
}

QWidget *MainWindow::buildPostPage() {
  auto *page = new QWidget;
  auto *split = new QSplitter;
  auto *root = new QHBoxLayout(page);
  root->setContentsMargins(0, 0, 0, 0);
  root->addWidget(split);

  // Column 1: result frames
  auto *col1 = new QWidget;
  auto *l1 = new QVBoxLayout(col1);
  l1->addWidget(new QLabel(QStringLiteral("结果帧")));
  frame_box_ = new QComboBox;
  l1->addWidget(frame_box_);
  frame_slider_ = new QSlider(Qt::Horizontal);
  l1->addWidget(frame_slider_);
  auto *nav = new QHBoxLayout;
  auto *first = new QPushButton(QStringLiteral("首帧"));
  auto *prev = new QPushButton(QStringLiteral("上一帧"));
  auto *next = new QPushButton(QStringLiteral("下一帧"));
  auto *last = new QPushButton(QStringLiteral("末帧"));
  nav->addWidget(first);
  nav->addWidget(prev);
  nav->addWidget(next);
  nav->addWidget(last);
  l1->addLayout(nav);
  auto *jump_row = new QHBoxLayout;
  jump_row->addWidget(new QLabel(QStringLiteral("跳到帧")));
  frame_jump_spin_ = new QSpinBox;
  frame_jump_spin_->setMinimum(1);
  frame_jump_spin_->setMaximum(1);
  frame_jump_spin_->setToolTip(QStringLiteral("输入帧号（从 1 开始，类似 ParaView）后回车或点跳转"));
  jump_row->addWidget(frame_jump_spin_, 1);
  auto *jump_go = new QPushButton(QStringLiteral("跳转"));
  jump_row->addWidget(jump_go);
  l1->addLayout(jump_row);
  frame_tree_ = new QTreeWidget;
  frame_tree_->setHeaderHidden(true);
  frame_tree_->setRootIsDecorated(true);  // + / - expand
  frame_tree_->setAnimated(true);
  frame_tree_->setExpandsOnDoubleClick(true);
  l1->addWidget(frame_tree_, 1);
  connect(frame_tree_, &QTreeWidget::itemClicked, this, [this](QTreeWidgetItem *item, int) {
    if (!item || !frame_box_) return;
    const int idx = item->data(0, Qt::UserRole).toInt();
    if (idx >= 0 && idx < frame_box_->count()) frame_box_->setCurrentIndex(idx);
  });
  col1->setMinimumWidth(220);
  col1->setMaximumWidth(280);
  split->addWidget(col1);

  // Column 2: tools / display options
  auto *col2 = new QWidget;
  auto *l2 = new QVBoxLayout(col2);
  auto *ref = new QPushButton(QStringLiteral("刷新列表"));
  auto *load = new QPushButton(QStringLiteral("加载当前帧"));
  auto *opendir = new QPushButton(QStringLiteral("打开结果目录"));
  auto *loadv = new QPushButton(QStringLiteral("加载 VTP/VTI…"));
  loadv->setToolTip(QStringLiteral("粒子结果用 VTP；电磁背景网格用 EmFieldGrid.vti。\n"
                                   "色标可选 CurrentDensityRms / LorentzForceMag / JouleHeat。"));
  auto *pv = new QPushButton(QStringLiteral("在 ParaView 中打开"));
  for (auto *b : {ref, load, opendir, loadv, pv}) l2->addWidget(b);
  auto *post_tog = new QHBoxLayout;
  auto *pg = new QPushButton(QStringLiteral("仅几何"));
  auto *pp = new QPushButton(QStringLiteral("仅粒子"));
  auto *pb = new QPushButton(QStringLiteral("几何+粒子"));
  post_tog->addWidget(pg);
  post_tog->addWidget(pp);
  post_tog->addWidget(pb);
  l2->addLayout(post_tog);
  connect(pg, &QPushButton::clicked, this, &MainWindow::setPostShowGeometryOnly);
  connect(pp, &QPushButton::clicked, this, &MainWindow::setPostShowParticlesOnly);
  connect(pb, &QPushButton::clicked, this, &MainWindow::setPostShowBoth);
  l2->addWidget(new QLabel(QStringLiteral("显示对象（勾选）")));
  post_geom_tree_ = new QTreeWidget;
  post_geom_tree_->setHeaderLabels({QStringLiteral("显示"), QStringLiteral("对象")});
  post_geom_tree_->setMinimumHeight(120);
  l2->addWidget(post_geom_tree_, 1);
  l2->addWidget(new QLabel(QStringLiteral("粒子高斯半径")));
  post_radius_slider_ = new QSlider(Qt::Horizontal);
  post_radius_slider_->setRange(1, 200);
  post_radius_slider_->setValue(50);
  l2->addWidget(post_radius_slider_);
  post_radius_ = new QDoubleSpinBox;
  post_radius_->setDecimals(5);
  post_radius_->setRange(0.0001, 0.05);
  post_radius_->setValue(0.005);
  post_radius_->setSuffix(QStringLiteral(" m"));
  l2->addWidget(post_radius_);
  l2->addWidget(new QLabel(QStringLiteral("着色场")));
  post_field_ = new QComboBox;
  post_field_->addItem(QStringLiteral("纯色 (不上色)"), QString());
  l2->addWidget(post_field_);
  auto *prescale = new QPushButton(QStringLiteral("色标：按当前帧重标定"));
  prescale->setToolTip(QStringLiteral("用当前帧该场的最小/最大值锁定色标范围。"));
  l2->addWidget(prescale);
  auto *prescale_all = new QPushButton(QStringLiteral("色标：按全部帧重标定"));
  prescale_all->setToolTip(QStringLiteral("扫描结果目录全部帧，用全局最小/最大值锁定色标，便于跨帧对比。"));
  l2->addWidget(prescale_all);
  l2->addWidget(new QLabel(QStringLiteral("切片平面")));
  post_clip_ = new QComboBox;
  post_clip_->addItems({QStringLiteral("关"), QStringLiteral("X平面"), QStringLiteral("Y平面"), QStringLiteral("Z平面")});
  l2->addWidget(post_clip_);
  post_clip_frac_ = new QSlider(Qt::Horizontal);
  post_clip_frac_->setRange(0, 100);
  post_clip_frac_->setValue(50);
  post_clip_frac_->setToolTip(QStringLiteral("切片位置 0–100%"));
  l2->addWidget(post_clip_frac_);
  l2->addStretch();
  col2->setMinimumWidth(240);
  col2->setMaximumWidth(300);
  split->addWidget(col2);

  post_view_tabs_ = new QTabWidget;
  view_post_ = new VtkViewWidget;
  post_view_tabs_->addTab(view_post_, QStringLiteral("场 / 粒子"));

  auto *curve_page = new QWidget;
  auto *curve_lay = new QVBoxLayout(curve_page);
  auto *curve_top = new QHBoxLayout;
  curve_top->addWidget(new QLabel(QStringLiteral("曲线")));
  post_curve_series_ = new QComboBox;
  post_curve_series_->setMinimumWidth(220);
  post_curve_series_->setToolTip(QStringLiteral("热电偶与其它测点/监控量随时间变化（来自结果目录 CSV）。"));
  curve_top->addWidget(post_curve_series_, 1);
  auto *curve_ref = new QPushButton(QStringLiteral("从结果目录重载"));
  curve_top->addWidget(curve_ref);
  curve_lay->addLayout(curve_top);
  post_curve_plot_ = new MonitorPlotWidget;
  curve_lay->addWidget(post_curve_plot_, 1);
  post_curve_hint_ = new QLabel(
      QStringLiteral("打开结果目录后，可在此查看热电偶 T 及其它时间序列。先点左侧「打开结果目录」或计算完成自动关联。"));
  post_curve_hint_->setWordWrap(true);
  curve_lay->addWidget(post_curve_hint_);
  post_view_tabs_->addTab(curve_page, QStringLiteral("曲线"));
  split->addWidget(post_view_tabs_);
  split->setStretchFactor(2, 1);

  connect(post_curve_series_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this](int) {
    if (post_curve_plot_ && post_curve_series_)
      post_curve_plot_->setActiveSeries(post_curve_series_->currentData().toString());
  });
  connect(curve_ref, &QPushButton::clicked, this, [this] { loadPostCurvesFromRunDir(current_run_dir_); });

  connect(ref, &QPushButton::clicked, this, &MainWindow::refreshPostFrames);
  connect(load, &QPushButton::clicked, this, &MainWindow::loadCurrentPostFrame);
  connect(opendir, &QPushButton::clicked, this, &MainWindow::openRunDirectory);
  connect(loadv, &QPushButton::clicked, this, &MainWindow::loadVtpFile);
  connect(pv, &QPushButton::clicked, this, &MainWindow::openInParaView);
  connect(frame_box_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, &MainWindow::onPostFrameChanged);
  connect(frame_slider_, &QSlider::valueChanged, this, [this](int v) {
    if (frame_box_->count() > 0) frame_box_->setCurrentIndex(v);
  });
  connect(prev, &QPushButton::clicked, this, [this] {
    if (frame_box_->currentIndex() > 0) frame_box_->setCurrentIndex(frame_box_->currentIndex() - 1);
  });
  connect(next, &QPushButton::clicked, this, [this] {
    if (frame_box_->currentIndex() + 1 < frame_box_->count()) frame_box_->setCurrentIndex(frame_box_->currentIndex() + 1);
  });
  connect(first, &QPushButton::clicked, this, &MainWindow::jumpPostFirstFrame);
  connect(last, &QPushButton::clicked, this, &MainWindow::jumpPostLastFrame);
  connect(jump_go, &QPushButton::clicked, this, &MainWindow::jumpPostFrameBySpin);
  connect(frame_jump_spin_, &QSpinBox::editingFinished, this, &MainWindow::jumpPostFrameBySpin);
  connect(post_radius_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, [this](double v) {
    if (post_radius_slider_) {
      post_radius_slider_->blockSignals(true);
      post_radius_slider_->setValue(int(v / 0.0001));
      post_radius_slider_->blockSignals(false);
    }
    view_post_->setParticleRadius(v);
  });
  connect(post_radius_slider_, &QSlider::valueChanged, this, [this](int v) {
    const double r = v * 0.0001;
    post_radius_->blockSignals(true);
    post_radius_->setValue(r);
    post_radius_->blockSignals(false);
    view_post_->setParticleRadius(r);
  });
  connect(post_field_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this](int i) {
    if (!view_post_ || !post_field_) return;
    post_color_field_ = post_field_->itemData(i).toString();
    post_legend_locked_ = false;
    QApplication::setOverrideCursor(Qt::WaitCursor);
    view_post_->setColorField(post_color_field_, true);
    view_post_->render();
    QApplication::restoreOverrideCursor();
  });
  connect(prescale, &QPushButton::clicked, this, &MainWindow::rescalePostLegendCurrent);
  connect(prescale_all, &QPushButton::clicked, this, &MainWindow::rescalePostLegendAllFrames);
  connect(post_clip_, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this](int i) {
    view_post_->setClipEnabled(i > 0);
    if (i > 0) {
      view_post_->setClipAxis(i - 1);
      if (post_clip_frac_) view_post_->setClipOriginFraction(post_clip_frac_->value() / 100.0);
    }
  });
  connect(post_clip_frac_, &QSlider::valueChanged, this, [this](int v) {
    if (view_post_) view_post_->setClipOriginFraction(v / 100.0);
  });
  connect(view_post_, &VtkViewWidget::fieldsChanged, this, [this](const QStringList &fields) {
    const QString prefer = post_color_field_.isEmpty() ? post_field_->currentData().toString() : post_color_field_;
    post_field_->blockSignals(true);
    post_field_->clear();
    post_field_->addItem(QStringLiteral("纯色 (不上色)"), QString());
    for (const auto &f : fields) post_field_->addItem(f, f);
    int idx = post_field_->findData(prefer);
    if (idx < 0) {
      // common aliases
      for (const auto &cand :
           {QStringLiteral("Temperature"), QStringLiteral("JouleHeat"), QStringLiteral("JouleHeatEdgeReconComplex"),
            QStringLiteral("Velocity"), QStringLiteral("T"), QStringLiteral("Pressure"), QStringLiteral("Density")}) {
        idx = post_field_->findData(cand);
        if (idx >= 0) break;
      }
    }
    post_field_->setCurrentIndex(idx >= 0 ? idx : 0);
    post_color_field_ = post_field_->currentData().toString();
    post_field_->blockSignals(false);
    view_post_->setColorField(post_color_field_, !post_legend_locked_);
    if (post_legend_locked_) view_post_->setLegendRange(post_legend_min_, post_legend_max_);
  });
  connect(post_geom_tree_, &QTreeWidget::itemChanged, this, [this](QTreeWidgetItem *item, int) {
    const QString name = item->data(0, Qt::UserRole).toString();
    const bool checked = item->checkState(0) == Qt::Checked;
    post_visibility_[name] = checked;
    if (name.startsWith(QStringLiteral("__post_particles__/"))) {
      const QString ser = name.mid(QStringLiteral("__post_particles__/").size());
      const bool on = (post_display_mode_ != 0) && checked;
      view_post_->setParticleVisible(ser, on);
    } else if (name == QStringLiteral("__post_particles__")) {
      for (const auto &pn : view_post_->particleNames())
        view_post_->setParticleVisible(pn, (post_display_mode_ != 0) && checked);
    } else {
      view_post_->setGeometryVisible(name, (post_display_mode_ != 1) && checked);
    }
  });
  return page;
}

QString MainWindow::linuxSrcRoot() const {
  const QByteArray env = qgetenv("OPHELIE_LINUX_SRC");
  if (!env.isEmpty()) return QFileInfo(QString::fromUtf8(env)).absoluteFilePath();
  QDir d(QCoreApplication::applicationDirPath());
  const QString cand = QFileInfo(d.absoluteFilePath(QStringLiteral("../.."))).absoluteFilePath();
  if (QFileInfo::exists(cand + QStringLiteral("/bin/coldcrucible-solver"))) return cand;
  const QString from_cwd = QDir::current().absoluteFilePath(QStringLiteral("docs/ophelie/software/linux_src"));
  if (QFileInfo::exists(from_cwd + QStringLiteral("/bin/coldcrucible-solver"))) return from_cwd;
  return {};
}

QString MainWindow::defaultSolverPath() const {
  const QByteArray env = qgetenv("OPHELIE_SOLVER");
  if (!env.isEmpty()) return QString::fromUtf8(env);
  const QString root = linuxSrcRoot();
  if (!root.isEmpty()) {
    const QString p = root + QStringLiteral("/bin/coldcrucible-solver");
    if (QFileInfo::exists(p)) return p;
  }
  return {};
}

QString MainWindow::cadImportToolPath() const {
  const QByteArray env = qgetenv("OPHELIE_CAD_IMPORT");
  if (!env.isEmpty() && QFileInfo::exists(QString::fromUtf8(env))) return QString::fromUtf8(env);

  const QString app_dir = QCoreApplication::applicationDirPath();
  const QStringList near_app = {
      app_dir + QStringLiteral("/ophelie-cad-import"),
      app_dir + QStringLiteral("/../bin/ophelie-cad-import"),
      QFileInfo(app_dir + QStringLiteral("/../../bin/ophelie-cad-import")).absoluteFilePath(),
  };
  for (const QString &p : near_app) {
    if (QFileInfo::exists(p)) return QFileInfo(p).absoluteFilePath();
  }

  const QString root = linuxSrcRoot();
  if (!root.isEmpty()) {
    const QStringList from_root = {
        root + QStringLiteral("/bin/ophelie-cad-import"),
        root + QStringLiteral("/cad_import/build/ophelie-cad-import"),
    };
    for (const QString &p : from_root) {
      if (QFileInfo::exists(p)) return QFileInfo(p).absoluteFilePath();
    }
  }

  const QString which = QStandardPaths::findExecutable(QStringLiteral("ophelie-cad-import"));
  if (!which.isEmpty()) return which;
  return {};
}

bool MainWindow::convertCadToStl(const QString &cadPath, const QString &stlOutPath,
                                 const QString &reportPath, QString *error, QString *info) const {
  const QString tool = cadImportToolPath();
  if (tool.isEmpty()) {
    if (error)
      *error = QStringLiteral(
          "找不到 CAD 导入工具。请设置 OPHELIE_CAD_IMPORT，或确保 linux_src/bin/ 下有该工具。");
    return false;
  }

  // Preview-start defaults from the CAD import plan (0.1 mm, 0.2 rad).
  double lin_m = 1.0e-4;
  if (project_.dpM() > 0.0) lin_m = std::min(0.1 * project_.dpM(), 1.0e-4);

  auto runMode = [&](const QString &mode, QString *detail_out, QString *code_out) -> int {
    QFile::remove(stlOutPath);
    QStringList args;
    args << QStringLiteral("--input") << cadPath << QStringLiteral("--output") << stlOutPath
         << QStringLiteral("--report") << reportPath << QStringLiteral("--output-unit")
         << QStringLiteral("mm") << QStringLiteral("--linear-deflection-m") << QString::number(lin_m, 'g', 8)
         << QStringLiteral("--angular-deflection-rad") << QStringLiteral("0.2")
         << QStringLiteral("--mode") << mode;

    QProcess proc;
    proc.setProcessChannelMode(QProcess::MergedChannels);
    proc.start(tool, args);
    if (!proc.waitForStarted(10000)) {
      if (detail_out) *detail_out = QStringLiteral("无法启动 CAD 转换工具: %1").arg(tool);
      return -1;
    }
    const qint64 deadline = QDateTime::currentMSecsSinceEpoch() + 10LL * 60LL * 1000LL;
    while (!proc.waitForFinished(200)) {
      QCoreApplication::processEvents(QEventLoop::AllEvents, 50);
      if (proc.state() == QProcess::NotRunning) break;
      if (QDateTime::currentMSecsSinceEpoch() > deadline) {
        proc.kill();
        proc.waitForFinished(3000);
        if (detail_out) *detail_out = QStringLiteral("CAD 转换超时（>10 分钟）");
        return -2;
      }
    }
    const QByteArray out = proc.readAllStandardOutput() + proc.readAllStandardError();
    QString detail = QString::fromLocal8Bit(out).trimmed();
    QString code;
    if (QFileInfo::exists(reportPath)) {
      QFile rf(reportPath);
      if (rf.open(QIODevice::ReadOnly)) {
        const auto doc = QJsonDocument::fromJson(rf.readAll());
        const auto o = doc.object();
        const QString msg = o.value(QStringLiteral("error_message")).toString();
        code = o.value(QStringLiteral("error_code")).toString();
        const QString stage = o.value(QStringLiteral("error_stage")).toString();
        if (!msg.isEmpty()) detail = QStringLiteral("[%1/%2] %3").arg(code, stage, msg);
      }
    }
    if (detail_out) *detail_out = detail;
    if (code_out) *code_out = code;
    if (proc.exitStatus() != QProcess::NormalExit) return -3;
    return proc.exitCode();
  };

  QString detail;
  QString code;
  int rc = runMode(QStringLiteral("volume"), &detail, &code);
  if (rc == 0 && QFileInfo::exists(stlOutPath) && QFileInfo(stlOutPath).size() > 0) {
    if (info) info->clear();
    return true;
  }

  // IGES/STEP surface exports often fail closed-volume check — retry as display mesh.
  const bool open_vol = (code == QStringLiteral("VOLUME_OPEN")) ||
                        detail.contains(QStringLiteral("VOLUME_OPEN"), Qt::CaseInsensitive) ||
                        detail.contains(QStringLiteral("not a closed solid"), Qt::CaseInsensitive);
  if (open_vol) {
    QString detail2;
    QString code2;
    rc = runMode(QStringLiteral("preview"), &detail2, &code2);
    if (rc == 0 && QFileInfo::exists(stlOutPath) && QFileInfo(stlOutPath).size() > 0) {
      if (info)
        *info = QStringLiteral(
            "该 CAD（常见于 IGES）不是封闭实体，已按「曲面预览」转为 STL，可用于装配显示。\n"
            "若要用该几何做熔体填充，请在 SolidWorks 等软件中导出封闭实体 STEP，"
            "或继续用「参数化圆柱」生成粒子。");
      return true;
    }
    detail = detail2.isEmpty() ? detail : detail2;
  }

  if (error) {
    if (open_vol) {
      *error = QStringLiteral(
                   "CAD 不是封闭实体，且预览转换也失败。\n"
                   "IGES 经常只含曲面/开壳；请改为导出封闭实体 STEP，或先导出 STL。\n"
                   "技术信息: %1")
                   .arg(detail);
    } else {
      *error = QStringLiteral("CAD 转换失败 (exit %1): %2").arg(rc).arg(detail);
    }
  }
  return false;
}

void MainWindow::onCaseChanged(int index) {
  validated_ok_ = false;
  prep_check_acked_ = false;
  run_check_acked_ = false;
  if (validation_box_) {
    validation_box_->blockSignals(true);
    validation_box_->setCurrentIndex(0);
    validation_box_->blockSignals(false);
  }
  const bool stir = case_box_->itemData(index).toString() == QStringLiteral("stir");
  loadExample(stir);
}

void MainWindow::onValidationChanged(int index) {
  validated_ok_ = false;
  prep_check_acked_ = false;
  run_check_acked_ = false;
  if (!validation_box_) return;
  const QString id = validation_box_->itemData(index).toString();
  if (id.isEmpty()) {
    const bool stir = case_box_ && case_box_->currentData().toString() == QStringLiteral("stir");
    loadExample(stir);
    return;
  }
  loadValidationExample(id);
}

void MainWindow::loadExample(bool stirring) {
  case_allows_stir_toggle_ = stirring;
  validated_ok_ = false;
  const QString root = linuxSrcRoot();
  if (root.isEmpty()) {
    QMessageBox::warning(this, QStringLiteral("找不到示例"),
                         QStringLiteral("请设置软件资源目录（OPHELIE_LINUX_SRC），或从仓库根启动。"));
    return;
  }
  const QString path = root + (stirring ? QStringLiteral("/examples/mechanical-stirring/case.json")
                                        : QStringLiteral("/examples/natural-convection/case.json"));
  loadProjectPath(path);
  applyDefaultProjectNameIfNeeded(stirring);
}

void MainWindow::loadValidationExample(const QString &relDir) {
  case_allows_stir_toggle_ = false;
  validated_ok_ = false;
  const QString root = linuxSrcRoot();
  if (root.isEmpty()) {
    QMessageBox::warning(this, QStringLiteral("找不到示例"),
                         QStringLiteral("请设置软件资源目录（OPHELIE_LINUX_SRC），或从仓库根启动。"));
    return;
  }
  const QString path = root + QStringLiteral("/examples/validation/") + relDir + QStringLiteral("/case.json");
  loadProjectPath(path);
}

bool MainWindow::isValidationProject() const {
  return project_.root().value(QStringLiteral("case_kind")).toString() == QStringLiteral("validation") ||
         project_.root().value(QStringLiteral("schema_version")).toString() ==
             QStringLiteral("ophelie-validation-2026-12-03");
}

bool MainWindow::isFrenchStirringValidation() const {
  if (!isValidationProject()) return false;
  const QString cid = project_.root().value(QStringLiteral("case_id")).toString();
  const QString key = project_.root().value(QStringLiteral("binary_key")).toString();
  const QString abs = QFileInfo(project_.casePath()).absolutePath();
  return key == QStringLiteral("val_french_stir") || cid.contains(QStringLiteral("french")) ||
         cid.contains(QStringLiteral("stirring_em")) ||
         abs.contains(QStringLiteral("/validation/french_stirring_em"));
}

bool MainWindow::isTeam7Validation() const {
  if (!isValidationProject()) return false;
  const QString cid = project_.root().value(QStringLiteral("case_id")).toString();
  const QString key = project_.root().value(QStringLiteral("binary_key")).toString();
  const QString abs = QFileInfo(project_.casePath()).absolutePath();
  return key == QStringLiteral("val_team7") || cid.contains(QStringLiteral("team7")) ||
         abs.contains(QStringLiteral("/validation/team7_aphi"));
}

bool MainWindow::validationPhysicsLocked() const {
  return isValidationProject() && !isFrenchStirringValidation();
}

void MainWindow::openCustomProject() {
  const QString path = QFileDialog::getOpenFileName(this, QStringLiteral("打开 case.json"), {},
                                                    QStringLiteral("Case (case.json)"));
  if (!path.isEmpty()) loadProjectPath(path);
}

void MainWindow::loadProjectPath(const QString &path) {
  QString err;
  if (!project_.load(path, &err)) {
    QMessageBox::warning(this, QStringLiteral("打开失败"), err);
    return;
  }
  const bool validation = isValidationProject();
  case_allows_stir_toggle_ = !validation && project_.stirringEnabled();
  if (case_box_) {
    case_box_->blockSignals(true);
    if (!validation) case_box_->setCurrentIndex(project_.stirringEnabled() ? 1 : 0);
    case_box_->blockSignals(false);
  }
  if (validation_box_) {
    QString want;
    const QString cid = project_.root().value(QStringLiteral("case_id")).toString();
    if (cid.contains(QStringLiteral("french")) || cid.contains(QStringLiteral("stirring_em")))
      want = QStringLiteral("french_stirring_em");
    else if (cid.contains(QStringLiteral("team7")))
      want = QStringLiteral("team7_aphi");
    else if (cid.contains(QStringLiteral("cylinder"))) want = QStringLiteral("analytic_cylinder");
    else if (cid.contains(QStringLiteral("dvd")) || cid.contains(QStringLiteral("square_cavity_nc")))
      want = QStringLiteral("dvd_cavity");
    else if (cid.contains(QStringLiteral("heating")) || cid.contains(QStringLiteral("thermal1d")))
      want = QStringLiteral("cavity_heating");
    else if (cid.contains(QStringLiteral("zheng"))) want = QStringLiteral("zheng_fig12");
    else if (cid.contains(QStringLiteral("viscous"))) want = QStringLiteral("order_viscous");
    else if (cid.contains(QStringLiteral("heat_order")) || cid.contains(QStringLiteral("heat")))
      want = QStringLiteral("order_heat");
    else if (cid.contains(QStringLiteral("fzg"))) want = QStringLiteral("fzg_typec_piv");
    // Prefer path segment when available.
    const QString abs = QFileInfo(path).absolutePath();
    for (const auto &id :
         {QStringLiteral("french_stirring_em"), QStringLiteral("team7_aphi"), QStringLiteral("analytic_cylinder"),
          QStringLiteral("dvd_cavity"), QStringLiteral("cavity_heating"), QStringLiteral("zheng_fig12"),
          QStringLiteral("order_viscous"), QStringLiteral("order_heat"), QStringLiteral("fzg_typec_piv")}) {
      if (abs.contains(QStringLiteral("/validation/") + id)) {
        want = id;
        break;
      }
    }
    validation_box_->blockSignals(true);
    const int i = validation_box_->findData(want);
    validation_box_->setCurrentIndex(validation ? (i >= 0 ? i : 0) : 0);
    validation_box_->blockSignals(false);
  }
  pre_geom_user_check_.clear();
  pre_display_mode_ = 2;
  if (view_mode_) {
    view_mode_->blockSignals(true);
    view_mode_->setCurrentIndex(2);
    view_mode_->blockSignals(false);
  }
  refreshUiFromProject();
  reloadAssemblyView();
  onLogLine(QStringLiteral("已打开示例/项目: %1").arg(path));
}

void MainWindow::refreshUiFromProject() {
  if (project_name_edit_) {
    QString nm = project_.projectName().trimmed();
    // Keep Doc248 product names; only replace empty / legacy "开发短跑" placeholders.
    if (nm.isEmpty() || nm.contains(QStringLiteral("开发短跑")))
      nm = defaultProjectName(project_.stirringEnabled());
    project_name_edit_->setText(nm);
    project_.setProjectName(nm);
  }
  if (stir_box_) {
    stir_box_->setVisible(case_allows_stir_toggle_);
    stir_box_->blockSignals(true);
    stir_box_->setChecked(project_.stirringEnabled());
    stir_box_->blockSignals(false);
    stir_box_->setEnabled(case_allows_stir_toggle_);
  }
  if (paddle_mode_box_) {
    const bool show = case_allows_stir_toggle_ && project_.stirringEnabled();
    paddle_mode_box_->setVisible(show);
    if (paddle_mode_label_) paddle_mode_label_->setVisible(show);
    const QString want = project_.paddleIsRigid() ? QStringLiteral("prescribed_rigid_rotation")
                                                 : QStringLiteral("elastic_driven");
    const int i = paddle_mode_box_->findData(want);
    paddle_mode_box_->blockSignals(true);
    paddle_mode_box_->setCurrentIndex(i >= 0 ? i : 0);
    paddle_mode_box_->blockSignals(false);
    paddle_mode_box_->setEnabled(show);
  }

  melt_mm_->setValue(project_.meltHeightM() * 1000.0);
  t0_spin_->setValue(project_.tInitialK());
  {
    const int i = heat_mode_->findData(project_.heatingMode());
    heat_mode_->setCurrentIndex(i >= 0 ? i : 0);
  }
  if (cooling_mode_) {
    const int i = cooling_mode_->findData(project_.thermalBoundaryMode());
    cooling_mode_->blockSignals(true);
    cooling_mode_->setCurrentIndex(i >= 0 ? i : 0);
    cooling_mode_->blockSignals(false);
    if (h_side_spin_) h_side_spin_->setValue(project_.thermalHSide());
    if (h_bottom_spin_) h_bottom_spin_->setValue(project_.thermalHBottom());
    if (h_free_spin_) h_free_spin_->setValue(project_.thermalHFree());
    if (emissivity_spin_) emissivity_spin_->setValue(project_.thermalEmissivity());
    if (t_cool_spin_) t_cool_spin_->setValue(project_.thermalTCoolK());
    applyCoolingBoundaryPreset(false);
  }
  power_kw_->setValue(project_.meltAbsorbedPowerW() / 1000.0);
  dp_mm_->setValue(project_.dpM() * 1000.0);
  end_spin_->setValue(project_.endTimeS());
  out_int_spin_->setValue(project_.outputIntervalS());
  {
    const QJsonObject run = project_.root().value(QStringLiteral("run")).toObject();
    if (write_checkpoints_box_)
      write_checkpoints_box_->setChecked(run.value(QStringLiteral("write_checkpoints")).toBool(true));
    if (checkpoint_interval_spin_)
      checkpoint_interval_spin_->setValue(run.value(QStringLiteral("checkpoint_interval_s")).toDouble(2.0));
    if (restart_step_spin_) restart_step_spin_->setValue(run.value(QStringLiteral("restart_step")).toInt(0));
  }
  if (results_root_edit_) results_root_edit_->setText(project_.resultsRoot());
  {
    const QString be = project_.backend();
    const int i = backend_box_->findData(be);
    backend_box_->setCurrentIndex(i >= 0 ? i : 0);
    if (top_backend_box_) {
      const int t = top_backend_box_->findData(be);
      top_backend_box_->blockSignals(true);
      top_backend_box_->setCurrentIndex(t >= 0 ? t : 0);
      top_backend_box_->blockSignals(false);
    }
    if (run_backend_box_) {
      const int j = run_backend_box_->findData(be);
      if (j >= 0) run_backend_box_->setCurrentIndex(j);
    }
  }
  rpm_spin_->setValue(project_.rpm());
  rpm_spin_->setEnabled(project_.stirringEnabled());
  paddle_h_mm_->setValue(project_.paddleLowestHeightM() * 1000.0);
  paddle_h_mm_->setEnabled(project_.stirringEnabled());
  ramp_spin_->setValue(project_.omegaRampS());
  ramp_spin_->setEnabled(project_.stirringEnabled());
  applyPaddleModeUi();
  if (display_dp_coil_mm_) display_dp_coil_mm_->setValue(project_.displayDpCoilM() * 1000.0);
  if (display_dp_cooling_mm_) display_dp_cooling_mm_->setValue(project_.displayDpCoolingM() * 1000.0);
  sigma_spin_->setValue(project_.sigma());
  mu_spin_->setValue(project_.mu());
  if (sigma_model_) {
    QString sm = project_.sigmaModel();
    if (sm == QStringLiteral("formula")) sm = QStringLiteral("constant");
    const int i = sigma_model_->findData(sm);
    sigma_model_->setCurrentIndex(i >= 0 ? i : 0);
  }
  if (sigma_csv_edit_) {
    sigma_csv_edit_->setText(project_.sigmaCsv());
    sigma_csv_edit_->setToolTip(project_.sigmaCsv());
  }
  if (mu_model_) {
    QString mm = project_.muModel();
    if (mm == QStringLiteral("formula")) mm = QStringLiteral("constant");
    const int i = mu_model_->findData(mm);
    mu_model_->setCurrentIndex(i >= 0 ? i : 0);
  }
  if (mu_csv_edit_) {
    mu_csv_edit_->setText(project_.muCsv());
    mu_csv_edit_->setToolTip(project_.muCsv());
  }
  rho_spin_->setValue(project_.rho());
  cp_spin_->setValue(project_.cp());
  k_spin_->setValue(project_.conductivity());
  beta_spin_->setValue(project_.beta());
  if (buoyancy_model_box_) {
    const int i = buoyancy_model_box_->findData(project_.buoyancyModel());
    buoyancy_model_box_->setCurrentIndex(i >= 0 ? i : 0);
    buoyancy_model_box_->setEnabled(!project_.stirringEnabled());
    buoyancy_model_box_->setToolTip(
        project_.stirringEnabled()
            ? QStringLiteral("浮力模型仅自然对流 / NC 工况使用。")
            : QStringLiteral("自然对流 / NC 工况使用。\n"
                             "自定义：用「二次开发…」导入模板并重编 nc_run，"
                             "再选此项（见 SECONDARY_DEV.md）。"));
  }
  if (paddle_constitutive_box_) {
    const int i = paddle_constitutive_box_->findData(project_.paddleConstitutive());
    paddle_constitutive_box_->blockSignals(true);
    paddle_constitutive_box_->setCurrentIndex(i >= 0 ? i : 0);
    paddle_constitutive_box_->blockSignals(false);
  }
  if (paddle_young_spin_) paddle_young_spin_->setValue(project_.paddleYoungsModulusPa());
  freq_spin_->setValue(project_.frequencyHz());
  current_spin_->setValue(project_.coilCurrentA());
  {
    const QString hm = project_.heatingMode();
    if ((hm == QStringLiteral("spatial_frozen_q") || hm == QStringLiteral("fixed_absorbed_power")) &&
        (current_spin_->value() <= 0.0 || freq_spin_->value() <= 0.0)) {
      applyElectromagneticHeatingDefaults();
    }
  }
  applyHeatingModeUi();
  {
    const int i = crucible_mode_->findData(project_.crucibleGeomMode());
    crucible_mode_->setCurrentIndex(i >= 0 ? i : 0);
  }
  id_mm_->setValue(project_.crucibleInnerDiameterM() * 1000.0);
  if (project_.autoPlaceThermocouple()) project_.applyDefaultThermocouplePlacement();
  project_.applyDefaultPaddlePlacement();
  refreshGeometryOffsetSpinsFromProject();
  relax_spin_->setValue(project_.relaxSteps());
  vtp_every_spin_->setValue(project_.vtpEvery());
  hydro_spin_->setValue(project_.hydroSettleS());
  if (hydro_u_quiet_spin_) hydro_u_quiet_spin_->setValue(project_.hydroSettleUQuiet());
  if (hydro_quiet_steps_spin_) hydro_quiet_steps_spin_->setValue(project_.hydroSettleQuietSteps());
  if (hydro_min_time_spin_) hydro_min_time_spin_->setValue(project_.hydroSettleMinTimeS());

  param_title_->setText(project_.paramTitle());
  if (isFrenchStirringValidation()) {
    status_mode_->setText(QStringLiteral("模式: %1（参数可改）").arg(project_.projectName()));
    prep_hint_->setPlainText(
        QStringLiteral("冷坩埚搅拌 EM：模拟时长等与正式算例一样可改（「基本」页），不写死 end_time。\n"
                       "还可改换热系数、吸收功率、频率、转速等；开始计算时写入 argv。\n"
                       "出厂 Qmax 为 oneshot EM（thermo-em-coupling=off），避免周期 T→σ 漂移。\n"
                       "验收门控仍按文献 Qmax；改参后勿宣称出厂 ≤7% 自动成立。\n"
                       "整案约数十分钟属正常，请勿中途清空 runs/ 目录。"));
    refreshFrenchStirringUiFromLockedPhysics();
  } else if (isValidationProject()) {
    status_mode_->setText(QStringLiteral("模式: %1").arg(project_.projectName()));
    prep_hint_->setPlainText(
        QStringLiteral("专项算例（出厂参数已锁定）：选好算例后直接点「开始计算」即可，无需改参数页。\n"
                       "Zheng 等多数算例直跑专用二进制；冷坩埚搅拌 EM / TEAM7 需先生成粒子（Reload）。\n"
                       "对比写入 runs/…/validation_report.json；后处理可看粒子帧（若写出了 VTP）。\n"
                       "整案约数十分钟属正常，请勿中途清空 runs/ 目录。"));
  } else if (project_.stirringEnabled()) {
    status_mode_->setText(project_.paddleIsRigid()
                              ? QStringLiteral("模式: 机械搅拌 / 刚体桨")
                              : QStringLiteral("模式: 机械搅拌 / 弹性桨"));
    prep_hint_->setPlainText(
        QStringLiteral("机械搅拌：默认刚体桨 + 温场初场 + 规定热功率形状。\n"
                       "可在「桨模式」改选弹性（高级，短窗观察）；长跑请保持刚体。\n"
                       "流程：填写项目名 → 检查输入 → 生成粒子（须 H=230 mm Reload）→ 计算。"));
  } else {
    status_mode_->setText(QStringLiteral("模式: 自然对流"));
    prep_hint_->setPlainText(
        QStringLiteral("自然对流：温场初场 + 周期 EM + 目标吸收功率。\n"
                       "流程：填写项目名 → 检查输入 → 生成粒子（H=230）→ 计算。"));
  }
  project_info_->setPlainText(QStringLiteral("%1\n路径: %2")
                                  .arg(project_.acceptanceSummary(), project_.casePath()));

  // Body generation checkboxes
  if (body_gen_tree_) {
    body_gen_tree_->clear();
    auto addBody = [&](const QString &id, const QString &label, bool checked, bool enabled) {
      auto *it = new QTreeWidgetItem(body_gen_tree_);
      it->setFlags(enabled ? (it->flags() | Qt::ItemIsUserCheckable | Qt::ItemIsEnabled)
                           : ((it->flags() | Qt::ItemIsUserCheckable) & ~Qt::ItemIsEnabled));
      it->setCheckState(0, checked ? Qt::Checked : Qt::Unchecked);
      it->setText(0, id);
      it->setText(1, label);
      it->setData(0, Qt::UserRole, id);
      if (!enabled) it->setToolTip(0, QStringLiteral("仅几何参考"));
    };
    if (project_.stirringEnabled()) {
      addBody(QStringLiteral("glass"), QStringLiteral("熔体计算域 GlassBody（求解）"), true, true);
      addBody(QStringLiteral("rotor"), QStringLiteral("搅拌桨 Rotor（求解）"), true, true);
      addBody(QStringLiteral("wall"), QStringLiteral("数值壁 Wall（求解）"), true, true);
    } else {
      addBody(QStringLiteral("glass"), QStringLiteral("熔体计算域 GlassBody（求解）"), true, true);
    }
    addBody(QStringLiteral("coil"), QStringLiteral("感应线圈"), true, true);
    addBody(QStringLiteral("cooling_pipes"), QStringLiteral("水冷壁"), true, true);
    addBody(QStringLiteral("thermocouple"), QStringLiteral("热电偶"), false, false);
  }
  updateMeltPreviewBanner();
  setValidationParamsLocked(validationPhysicsLocked());
  if (isFrenchStirringValidation()) {
    // 法国搅拌：运行参数与正式算例一样可改；仍禁止切回产品 NC/搅拌主工况下拉。
    if (param_tabs_) param_tabs_->setEnabled(true);
    if (case_box_) case_box_->setEnabled(false);
    if (rpm_spin_) rpm_spin_->setEnabled(true);
    if (power_kw_) power_kw_->setEnabled(true);
    if (freq_spin_) freq_spin_->setEnabled(true);
    if (end_spin_) end_spin_->setEnabled(true);
    if (out_int_spin_) out_int_spin_->setEnabled(true);
    if (dp_mm_) dp_mm_->setEnabled(true);
    for (auto *w : {h_side_spin_, h_bottom_spin_, h_free_spin_, emissivity_spin_, t_cool_spin_}) {
      if (w) w->setEnabled(true);
    }
  }
}

void MainWindow::setValidationParamsLocked(bool locked) {
  if (param_tabs_) param_tabs_->setEnabled(!locked);
  // Keep project name editable so用户可另存结果目录；参数页本身灰掉。
  if (case_box_) case_box_->setEnabled(!locked);
}

namespace {
void replaceOrAppendArgvFlag(QJsonArray *argv, const QString &prefix, const QString &value) {
  if (!argv) return;
  for (int i = 0; i < argv->size(); ++i) {
    const QString s = argv->at(i).toString();
    if (s.startsWith(prefix)) {
      argv->replace(i, prefix + value);
      return;
    }
  }
  argv->append(prefix + value);
}

void removeArgvFlagByPrefix(QJsonArray *argv, const QString &prefix) {
  if (!argv) return;
  for (int i = argv->size() - 1; i >= 0; --i) {
    if (argv->at(i).toString().startsWith(prefix)) argv->removeAt(i);
  }
}
}  // namespace

void MainWindow::refreshFrenchStirringUiFromLockedPhysics() {
  const auto phys = project_.root().value(QStringLiteral("locked_physics")).toObject();
  const auto run = project_.root().value(QStringLiteral("run")).toObject();
  // end_time / output interval: same as product cases — owned by run{}, not locked_physics.
  if (end_spin_) {
    double end_s = run.value(QStringLiteral("end_time_s")).toDouble(10.0);
    if (!run.contains(QStringLiteral("end_time_s")) && phys.contains(QStringLiteral("end_time_s")))
      end_s = phys.value(QStringLiteral("end_time_s")).toDouble(10.0);
    end_spin_->setValue(end_s);
  }
  if (power_kw_)
    power_kw_->setValue(phys.value(QStringLiteral("target_absorbed_power_W")).toDouble(60000.0) / 1000.0);
  if (freq_spin_) freq_spin_->setValue(phys.value(QStringLiteral("frequency_Hz")).toDouble(282000.0));
  if (rpm_spin_) rpm_spin_->setValue(phys.value(QStringLiteral("rotation_rpm")).toDouble(10.0));
  if (h_side_spin_) h_side_spin_->setValue(phys.value(QStringLiteral("h_side")).toDouble(300.0));
  if (h_bottom_spin_) h_bottom_spin_->setValue(phys.value(QStringLiteral("h_bottom")).toDouble(300.0));
  if (h_free_spin_) h_free_spin_->setValue(phys.value(QStringLiteral("h_free")).toDouble(20.0));
  if (emissivity_spin_) emissivity_spin_->setValue(phys.value(QStringLiteral("emissivity")).toDouble(0.9));
  if (t_cool_spin_) t_cool_spin_->setValue(phys.value(QStringLiteral("t_cool_K")).toDouble(333.0));
  if (out_int_spin_) {
    double out_s = run.value(QStringLiteral("output_interval_s")).toDouble(2.0);
    if (!run.contains(QStringLiteral("output_interval_s")) && phys.contains(QStringLiteral("state_record_interval_s")))
      out_s = phys.value(QStringLiteral("state_record_interval_s")).toDouble(2.0);
    out_int_spin_->setValue(out_s);
  }
  if (dp_mm_) {
    const double dp = project_.root().value(QStringLiteral("geometry")).toObject().value(QStringLiteral("dp_m")).toDouble(0.005);
    dp_mm_->setValue(dp * 1000.0);
  }
}

void MainWindow::applyFrenchStirringParamsFromUi() {
  QJsonObject root = project_.root();
  QJsonArray argv = root.value(QStringLiteral("argv")).toArray();
  QJsonObject phys = root.value(QStringLiteral("locked_physics")).toObject();
  QJsonObject run = root.value(QStringLiteral("run")).toObject();
  QJsonObject geometry = root.value(QStringLiteral("geometry")).toObject();

  const double end_s = end_spin_ ? end_spin_->value() : run.value(QStringLiteral("end_time_s")).toDouble(10.0);
  const double power_w = power_kw_ ? power_kw_->value() * 1000.0
                                  : phys.value(QStringLiteral("target_absorbed_power_W")).toDouble(60000.0);
  const double freq = freq_spin_ ? freq_spin_->value() : phys.value(QStringLiteral("frequency_Hz")).toDouble(282000.0);
  const double rpm = rpm_spin_ ? rpm_spin_->value() : phys.value(QStringLiteral("rotation_rpm")).toDouble(10.0);
  const double h_side = h_side_spin_ ? h_side_spin_->value() : phys.value(QStringLiteral("h_side")).toDouble(300.0);
  const double h_bottom =
      h_bottom_spin_ ? h_bottom_spin_->value() : phys.value(QStringLiteral("h_bottom")).toDouble(300.0);
  const double h_free = h_free_spin_ ? h_free_spin_->value() : phys.value(QStringLiteral("h_free")).toDouble(20.0);
  const double eps = emissivity_spin_ ? emissivity_spin_->value() : phys.value(QStringLiteral("emissivity")).toDouble(0.9);
  const double t_cool = t_cool_spin_ ? t_cool_spin_->value() : phys.value(QStringLiteral("t_cool_K")).toDouble(333.0);
  const double state_dt = out_int_spin_ ? out_int_spin_->value()
                                        : run.value(QStringLiteral("output_interval_s")).toDouble(2.0);
  const double dp_m = dp_mm_ ? dp_mm_->value() / 1000.0 : geometry.value(QStringLiteral("dp_m")).toDouble(0.005);

  replaceOrAppendArgvFlag(&argv, QStringLiteral("--end-time="), QString::number(end_s, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--target-absorbed-power="), QString::number(power_w, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--frequency="), QString::number(freq, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--rotation-rpm="), QString::number(rpm, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--h-side="), QString::number(h_side, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--h-bottom="), QString::number(h_bottom, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--h-free="), QString::number(h_free, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--emissivity="), QString::number(eps, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--t-cool="), QString::number(t_cool, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--state-record-interval="), QString::number(state_dt, 'g', 12));
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--dp="), QString::number(dp_m, 'g', 12));
  // Factory Qmax gate: oneshot EM (no periodic T→σ refresh). Keep pinned when UI rewrites argv.
  replaceOrAppendArgvFlag(&argv, QStringLiteral("--thermo-em-coupling="), QStringLiteral("off"));
  removeArgvFlagByPrefix(&argv, QStringLiteral("--em-update-interval="));

  // Runtime knobs (end_time / output interval) live in run{} like product cases — not locked_physics.
  phys.remove(QStringLiteral("end_time_s"));
  phys.remove(QStringLiteral("state_record_interval_s"));
  phys.insert(QStringLiteral("target_absorbed_power_W"), power_w);
  phys.insert(QStringLiteral("frequency_Hz"), freq);
  phys.insert(QStringLiteral("rotation_rpm"), rpm);
  phys.insert(QStringLiteral("h_side"), h_side);
  phys.insert(QStringLiteral("h_bottom"), h_bottom);
  phys.insert(QStringLiteral("h_free"), h_free);
  phys.insert(QStringLiteral("emissivity"), eps);
  phys.insert(QStringLiteral("t_cool_K"), t_cool);
  phys.insert(QStringLiteral("thermo_em_coupling"), QStringLiteral("off"));
  phys.insert(QStringLiteral("note"),
              QStringLiteral("出厂 Qmax 用 oneshot EM（thermo-em-coupling=off）；"
                             "模拟时长等与正式算例一样可改（run.end_time_s）。"
                             "验收门控仍按文献 Qmax；改参后勿默认宣称出厂 ≤7%。"));

  run.insert(QStringLiteral("end_time_s"), end_s);
  run.insert(QStringLiteral("output_interval_s"), state_dt);
  geometry.insert(QStringLiteral("dp_m"), dp_m);

  root.insert(QStringLiteral("argv"), argv);
  root.insert(QStringLiteral("locked_physics"), phys);
  root.insert(QStringLiteral("run"), run);
  root.insert(QStringLiteral("geometry"), geometry);
  project_.setRoot(root);
}

void MainWindow::showValidationReportSummary(const QString &runDir) {
  if (runDir.isEmpty()) return;
  const QString vr = QDir(runDir).filePath(QStringLiteral("validation_report.json"));
  if (!QFileInfo::exists(vr)) return;
  QFile f(vr);
  if (!f.open(QIODevice::ReadOnly)) return;
  const auto o = QJsonDocument::fromJson(f.readAll()).object();
  QStringList lines;
  lines << QStringLiteral("算例对比摘要");
  const QString qty = o.value(QStringLiteral("compare_quantity")).toString();
  const QString refn = o.value(QStringLiteral("reference_note")).toString();
  const QString refv = o.value(QStringLiteral("reference_value")).toString();
  const QString meas = o.value(QStringLiteral("measured")).toString();
  const QString err = o.value(QStringLiteral("error")).toString();
  const QJsonValue tolv = o.value(QStringLiteral("tol"));
  const QString tol = tolv.isDouble() ? QString::number(tolv.toDouble())
                                     : (tolv.isString() ? tolv.toString()
                                                       : o.value(QStringLiteral("gate_tol")).toVariant().toString());
  if (!qty.isEmpty()) lines << QStringLiteral("对比量: %1").arg(qty);
  if (!refv.isEmpty()) lines << QStringLiteral("目标/参考值: %1").arg(refv);
  if (!refn.isEmpty()) lines << QStringLiteral("参考说明: %1").arg(refn);
  if (!meas.isEmpty()) lines << QStringLiteral("计算值: %1").arg(meas);
  if (!err.isEmpty()) lines << QStringLiteral("误差: %1").arg(err);
  if (!tol.isEmpty()) {
    bool ok = false;
    const double tol_f = tol.toDouble(&ok);
    if (ok && qty.contains(QStringLiteral("A2–B2")))
      lines << QStringLiteral("门槛: ≤%1%").arg(tol_f * 100.0, 0, 'f', 0);
    else
      lines << QStringLiteral("门槛: %1").arg(tol);
  }
  lines << QStringLiteral("passed=%1").arg(o.value(QStringLiteral("passed")).toInt());
  const auto details = o.value(QStringLiteral("details")).toObject();
  if (details.value(QStringLiteral("probe_line")).toString() == QStringLiteral("A2_B2")) {
    lines << QStringLiteral("测线: A2–B2；相位: 0°；取样: x=0…288 mm，步长 18 mm，共 %1 点")
                 .arg(details.value(QStringLiteral("n_points")).toInt(17));
    const QString table = details.value(QStringLiteral("table_csv")).toString();
    if (!table.isEmpty()) lines << QStringLiteral("对比表: %1").arg(table);
  }
  const QString head = o.value(QStringLiteral("headline")).toString();
  if (!head.isEmpty()) lines << head;
  lines << vr;
  if (monitor_text_) monitor_text_->setPlainText(lines.join(QLatin1Char('\n')));
  if (post_curve_hint_) {
    post_curve_hint_->setText(
        isTeam7Validation()
            ? QStringLiteral("%1\n（TEAM7 不展示粒子云图；对比见 metrics/A2_B2_phase0_table.csv）")
                  .arg(lines.mid(0, lines.size() - 1).join(QStringLiteral(" · ")))
            : QStringLiteral("%1\n（后处理场着色取决于本算例是否写出 VTP 帧）")
                  .arg(lines.mid(0, lines.size() - 1).join(QStringLiteral(" · "))));
  }
  // Ensure monitor can show validation-specific series if CSV has them.
  if (monitor_series_box_) {
    auto ensure = [&](const QString &name) {
      if (monitor_series_box_->findData(name) < 0) monitor_series_box_->addItem(name, name);
    };
    ensure(QStringLiteral("Qmax"));
    ensure(QStringLiteral("err_Qmax"));
    ensure(QStringLiteral("residual"));
  }
}

QString MainWindow::formatProbeTemperatureSummary(const QString &runDir) const {
  if (runDir.isEmpty()) return {};
  const QString jsonPath = QDir(runDir).filePath(QStringLiteral("probe_temperature_summary.json"));
  const QString txtPath = QDir(runDir).filePath(QStringLiteral("probe_temperature_summary.txt"));
  if (QFileInfo::exists(jsonPath)) {
    QFile f(jsonPath);
    if (f.open(QIODevice::ReadOnly)) {
      const auto o = QJsonDocument::fromJson(f.readAll()).object();
      const QString display = o.value(QStringLiteral("display_text_zh")).toString();
      if (!display.trimmed().isEmpty()) return display.trimmed();
      const auto arr = o.value(QStringLiteral("probes")).toArray();
      if (!arr.isEmpty()) {
        const double t_end = o.value(QStringLiteral("t_end_s")).toDouble();
        QStringList lines;
        lines << QStringLiteral("测点温度（末时刻 t≈%1 s）").arg(t_end, 0, 'f', 3);
        lines << QStringLiteral("------------------------------");
        for (const auto &v : arr) {
          const auto p = v.toObject();
          const QString label = p.value(QStringLiteral("label_zh")).toString(
              p.value(QStringLiteral("probe_id")).toString());
          const double tc = p.value(QStringLiteral("T_end_C")).toDouble();
          QString line = QStringLiteral("%1: %2 °C").arg(label).arg(tc, 0, 'f', 2);
          if (p.contains(QStringLiteral("target_C"))) {
            const double tgt = p.value(QStringLiteral("target_C")).toDouble();
            const double err = 100.0 * p.value(QStringLiteral("err_end_rel")).toDouble();
            line += QStringLiteral("  （甲方参考 %1 °C，相对误差 %2%）")
                        .arg(tgt, 0, 'f', 2)
                        .arg(err, 0, 'f', 2);
          }
          lines << line;
        }
        return lines.join(QLatin1Char('\n'));
      }
    }
  }
  if (QFileInfo::exists(txtPath)) {
    QFile f(txtPath);
    if (f.open(QIODevice::ReadOnly | QIODevice::Text))
      return QString::fromUtf8(f.readAll()).trimmed();
  }
  // Fallback: parse probes_timeseries.csv last samples for known axis probes.
  const QString csvPath = QDir(runDir).filePath(QStringLiteral("probes_timeseries.csv"));
  if (!QFileInfo::exists(csvPath)) return {};
  QFile f(csvPath);
  if (!f.open(QIODevice::ReadOnly | QIODevice::Text)) return {};
  const QString header = QString::fromUtf8(f.readLine()).trimmed();
  const QStringList hcols = header.split(QLatin1Char(','));
  const int i_time = hcols.indexOf(QStringLiteral("time_s"));
  const int i_id = hcols.indexOf(QStringLiteral("probe_id"));
  int i_tc = hcols.indexOf(QStringLiteral("T_C"));
  const int i_tk = hcols.indexOf(QStringLiteral("T_K"));
  if (i_time < 0 || i_id < 0) return {};
  struct LastSample {
    double t = 0;
    double tc = 0;
    bool ok = false;
  };
  const QStringList want = {QStringLiteral("doc249_axis_depth_02cm"), QStringLiteral("doc249_axis_depth_07cm"),
                            QStringLiteral("doc249_axis_depth_12cm"), QStringLiteral("client_midradius_probe")};
  QMap<QString, LastSample> last;
  while (!f.atEnd()) {
    const QStringList cols = QString::fromUtf8(f.readLine()).trimmed().split(QLatin1Char(','));
    if (cols.size() <= std::max(i_time, i_id)) continue;
    const QString id = cols.at(i_id);
    if (!want.contains(id)) continue;
    bool ok_t = false, ok_v = false;
    const double t = cols.at(i_time).toDouble(&ok_t);
    double tc = 0.0;
    if (i_tc >= 0 && cols.size() > i_tc)
      tc = cols.at(i_tc).toDouble(&ok_v);
    else if (i_tk >= 0 && cols.size() > i_tk) {
      tc = cols.at(i_tk).toDouble(&ok_v);
      if (ok_v) tc -= 273.15;
    }
    if (!ok_t || !ok_v) continue;
    last[id] = LastSample{t, tc, true};
  }
  if (last.isEmpty()) return {};
  const QMap<QString, QString> labels = {
      {QStringLiteral("doc249_axis_depth_02cm"), QStringLiteral("轴线 · 液面下 2 cm")},
      {QStringLiteral("doc249_axis_depth_07cm"), QStringLiteral("轴线 · 液面下 7 cm")},
      {QStringLiteral("doc249_axis_depth_12cm"), QStringLiteral("轴线 · 液面下 12 cm")},
      {QStringLiteral("client_midradius_probe"), QStringLiteral("半径中间测点 · 液面下 12 cm")},
  };
  const QMap<QString, double> targets = {{QStringLiteral("doc249_axis_depth_02cm"), 817.54},
                                         {QStringLiteral("doc249_axis_depth_07cm"), 1068.82},
                                         {QStringLiteral("doc249_axis_depth_12cm"), 980.66}};
  double t_end = 0.0;
  for (const auto &id : want)
    if (last.value(id).ok) t_end = std::max(t_end, last.value(id).t);
  QStringList lines;
  lines << QStringLiteral("测点温度（末时刻 t≈%1 s）").arg(t_end, 0, 'f', 3);
  lines << QStringLiteral("------------------------------");
  for (const auto &id : want) {
    const auto s = last.value(id);
    if (!s.ok) continue;
    QString line = QStringLiteral("%1: %2 °C").arg(labels.value(id, id)).arg(s.tc, 0, 'f', 2);
    if (targets.contains(id)) {
      const double tgt = targets.value(id);
      const double err = 100.0 * std::abs(s.tc - tgt) / std::max(std::abs(tgt), 1e-9);
      line += QStringLiteral("  （甲方参考 %1 °C，相对误差 %2%）").arg(tgt, 0, 'f', 2).arg(err, 0, 'f', 2);
    }
    lines << line;
  }
  return lines.join(QLatin1Char('\n'));
}

void MainWindow::updateMeltPreviewBanner() {
  if (!melt_banner_) return;
  const double id = id_mm_->value();
  const double h = melt_mm_->value();
  melt_banner_->setText(
      QStringLiteral("目标熔体内径预览: Ø=%1 mm, H=%2 mm (半透明)。壳体 STL 不会随直径重生成；"
                     "选「参数化圆柱」再「生成粒子」才按新直径造熔体。")
          .arg(id, 0, 'f', 1)
          .arg(h, 0, 'f', 1));
}

void MainWindow::reloadAssemblyView() {
  view_pre_->clearAll();
  geom_tree_->blockSignals(true);
  geom_tree_->clear();
  int loaded = 0;
  const double tcx = project_.thermocoupleOffsetXM();
  const double tcy = project_.thermocoupleOffsetYM();
  const double tcz = project_.thermocoupleOffsetZM();
  const double px = project_.paddleOffsetXM();
  const double py = project_.paddleOffsetYM();
  const double pz = project_.paddleOffsetZM();
  for (const auto &c : kColors) {
    const QString role = QString::fromUtf8(c.role);
    const QString path = project_.roleStl(role);
    if (path.isEmpty() || !QFileInfo::exists(path)) continue;
    double ox = 0, oy = 0, oz = 0;
    bool abs_tip = false;
    if (role == QStringLiteral("thermocouple")) {
      ox = tcx;
      oy = tcy;
      oz = tcz;
      abs_tip = true;  // Z = 热电偶底部绝对高度（默认液面下 12 cm）
    } else if (role == QStringLiteral("paddle")) {
      ox = px;
      oy = py;
      // 外观桨 STL 以自身底面居中到 z=0；抬到「桨叶最低高度」与求解桨/熔体液面齐平
      oz = project_.paddleLowestHeightM() + pz;
      abs_tip = true;  // Z = 桨底绝对高度
    }
    const double op =
        (!project_.stirringEnabled() && role.startsWith(QStringLiteral("paddle"))) ? 0.25 : c.a;
    view_pre_->loadGeometry(path, role, c.r, c.g, c.b, op, true, ox, oy, oz, abs_tip);
    auto *item = new QTreeWidgetItem(geom_tree_);
    item->setFlags(item->flags() | Qt::ItemIsUserCheckable);
    const bool want = pre_geom_user_check_.value(QStringLiteral("g:") + role, true);
    item->setCheckState(0, want ? Qt::Checked : Qt::Unchecked);
    item->setText(0, QString::fromUtf8(c.label));
    item->setText(1, roleFileName(project_, role));
    item->setData(0, Qt::UserRole, role);
    item->setData(0, Qt::UserRole + 1, QStringLiteral("geometry"));
    item->setForeground(0, QColor::fromRgbF(c.r, c.g, c.b));
    ++loaded;
  }
  geom_tree_->blockSignals(false);
  applyPreGeomTreeChecksForMode();
  view_pre_->resetCamera();
  if (view_run_) {
    view_run_->clearGeometry();
    for (const auto &c : kColors) {
      const QString role = QString::fromUtf8(c.role);
      const QString path = project_.roleStl(role);
      if (path.isEmpty() || !QFileInfo::exists(path)) continue;
      double ox = 0, oy = 0, oz = 0;
      bool abs_tip = false;
      if (role == QStringLiteral("thermocouple")) {
        ox = tcx;
        oy = tcy;
        oz = tcz;
        abs_tip = true;
      } else if (role == QStringLiteral("paddle")) {
        ox = px;
        oy = py;
        oz = project_.paddleLowestHeightM() + pz;
        abs_tip = true;
      }
      const double op =
          (!project_.stirringEnabled() && role.startsWith(QStringLiteral("paddle"))) ? 0.25 : c.a;
      view_run_->loadGeometry(path, role, c.r, c.g, c.b, op, true, ox, oy, oz, abs_tip);
    }
    view_run_->resetCamera();
    // 重新装载几何后按前处理显示模式隐藏/显示（否则计算页会全显）
    syncGeomTreeVisibilityToView();
  }
  statusBar()->showMessage(QStringLiteral("已加载 %1 个几何; 勾选决定显示").arg(loaded), 5000);
}

void MainWindow::refreshGeometryOffsetSpinsFromProject() {
  auto set_mm = [](QDoubleSpinBox *s, double m) {
    if (!s) return;
    s->blockSignals(true);
    s->setValue(m * 1000.0);
    s->blockSignals(false);
  };
  set_mm(tc_x_mm_, project_.thermocoupleOffsetXM());
  set_mm(tc_y_mm_, project_.thermocoupleOffsetYM());
  set_mm(tc_z_mm_, project_.thermocoupleOffsetZM());
  set_mm(paddle_x_mm_, project_.paddleOffsetXM());
  set_mm(paddle_y_mm_, project_.paddleOffsetYM());
  set_mm(paddle_z_mm_, project_.paddleOffsetZM());
  if (auto_place_tc_) {
    auto_place_tc_->blockSignals(true);
    auto_place_tc_->setChecked(project_.autoPlaceThermocouple());
    auto_place_tc_->blockSignals(false);
  }
  if (tc_immerse_mm_) {
    tc_immerse_mm_->blockSignals(true);
    tc_immerse_mm_->setValue(project_.thermocoupleImmersionM() * 1000.0);
    tc_immerse_mm_->blockSignals(false);
  }
  if (clamp_top_mm_) {
    clamp_top_mm_->blockSignals(true);
    clamp_top_mm_->setValue(project_.clampTopBandM() * 1000.0);
    clamp_top_mm_->blockSignals(false);
  }
}

void MainWindow::applyGeometryOffsetsToView() {
  applyParamsToProject();
  reloadAssemblyView();
}

void MainWindow::loadPostCurvesFromRunDir(const QString &runDir) {
  if (!post_curve_plot_ || !post_curve_series_) return;
  post_curve_plot_->clear();
  post_curve_series_->blockSignals(true);
  post_curve_series_->clear();
  post_curve_series_->blockSignals(false);
  if (runDir.isEmpty() || !QDir(runDir).exists()) {
    if (post_curve_hint_)
      post_curve_hint_->setText(QStringLiteral("尚未选择结果目录。打开 runs/… 后可查看热电偶与其它曲线。"));
    return;
  }

  QStringList series;
  QMap<QString, QVector<QPointF>> buffered;  // fill via appendPoint after setSeriesNames

  // probes_timeseries.csv: time_s,probe_id,...,T_K,...
  const QString probes = QDir(runDir).filePath(QStringLiteral("probes_timeseries.csv"));
  if (QFileInfo::exists(probes)) {
    QFile f(probes);
    if (f.open(QIODevice::ReadOnly | QIODevice::Text)) {
      const QString header = QString::fromUtf8(f.readLine()).trimmed();
      const QStringList hcols = header.split(QLatin1Char(','));
      int i_time = hcols.indexOf(QStringLiteral("time_s"));
      int i_id = hcols.indexOf(QStringLiteral("probe_id"));
      int i_tc = hcols.indexOf(QStringLiteral("T_C"));
      int i_tk = hcols.indexOf(QStringLiteral("T_K"));
      if (i_time < 0) i_time = 0;
      if (i_id < 0) i_id = 1;
      while (!f.atEnd()) {
        const QString line = QString::fromUtf8(f.readLine()).trimmed();
        if (line.isEmpty()) continue;
        const QStringList cols = line.split(QLatin1Char(','));
        if (cols.size() <= std::max(i_time, i_id)) continue;
        bool ok_t = false, ok_v = false;
        const double t = cols.at(i_time).toDouble(&ok_t);
        double v = 0.0;
        if (i_tc >= 0 && cols.size() > i_tc) {
          v = cols.at(i_tc).toDouble(&ok_v);
        } else if (i_tk >= 0 && cols.size() > i_tk) {
          v = cols.at(i_tk).toDouble(&ok_v);
          if (ok_v) v -= 273.15;  // display °C
        } else if (cols.size() > 5) {
          v = cols.at(5).toDouble(&ok_v);
        }
        if (!ok_t || !ok_v) continue;
        QString id = cols.at(i_id);
        QString label = id;
        if (id.contains(QStringLiteral("thermocouple"), Qt::CaseInsensitive))
          label = QStringLiteral("热电偶 T (°C)");
        else if (id == QStringLiteral("doc249_axis_depth_02cm"))
          label = QStringLiteral("轴线 液面下2cm T (°C)");
        else if (id == QStringLiteral("doc249_axis_depth_07cm"))
          label = QStringLiteral("轴线 液面下7cm T (°C)");
        else if (id == QStringLiteral("doc249_axis_depth_12cm"))
          label = QStringLiteral("轴线 液面下12cm T (°C)");
        else if (id == QStringLiteral("client_midradius_probe"))
          label = QStringLiteral("半径中间测点 T (°C)");
        else
          label = QStringLiteral("%1 T (°C)").arg(id);
        if (!series.contains(label)) series << label;
        buffered[label].append(QPointF(t, v));
      }
    }
  }

  // monitor_timeseries.csv
  // 新格式: wall,phase,step,t,U_max,T_mean,dT,residual,msg；旧格式无 phase 列
  const QString mon = QDir(runDir).filePath(QStringLiteral("monitor_timeseries.csv"));
  if (QFileInfo::exists(mon)) {
    QFile f(mon);
    if (f.open(QIODevice::ReadOnly | QIODevice::Text)) {
      const QString header = QString::fromUtf8(f.readLine());
      const bool has_phase = header.contains(QStringLiteral("phase"));
      const int i_t = has_phase ? 3 : 2;
      const int i_u = has_phase ? 4 : 3;
      const int i_tm = has_phase ? 5 : 4;
      const int i_dt = has_phase ? 6 : 5;
      const int i_res = has_phase ? 7 : 6;
      const QStringList names = {QStringLiteral("U_max"), QStringLiteral("T_mean"), QStringLiteral("dT"),
                                 QStringLiteral("residual")};
      for (const auto &n : names)
        if (!series.contains(n)) series << n;
      while (!f.atEnd()) {
        const QString line = QString::fromUtf8(f.readLine()).trimmed();
        if (line.isEmpty()) continue;
        const QStringList cols = line.split(QLatin1Char(','));
        if (cols.size() <= i_res) continue;
        bool ok_t = false;
        const double t = cols.at(i_t).toDouble(&ok_t);
        if (!ok_t) continue;
        auto add = [&](int col, const QString &name) {
          if (col >= cols.size()) return;
          bool ok = false;
          const double v = cols.at(col).toDouble(&ok);
          if (ok) buffered[name].append(QPointF(t, v));
        };
        add(i_u, QStringLiteral("U_max"));
        add(i_tm, QStringLiteral("T_mean"));
        add(i_dt, QStringLiteral("dT"));
        add(i_res, QStringLiteral("residual"));
      }
    }
  }

  // FZG pinion profile: d_m vs V/Vt (literature + SPH)
  QStringList profileCandidates = {
      QDir(runDir).filePath(QStringLiteral("pinion_vs_literature_curves.csv")),
      QDir(runDir).filePath(QStringLiteral("metrics/pinion_vs_literature_curves.csv")),
  };
  for (const QString &prof : profileCandidates) {
    if (!QFileInfo::exists(prof)) continue;
    QFile f(prof);
    if (!f.open(QIODevice::ReadOnly | QIODevice::Text)) continue;
    const QString header = QString::fromUtf8(f.readLine()).trimmed();
    const QStringList hcols = header.split(QLatin1Char(','));
    const int i_d = hcols.indexOf(QStringLiteral("d_m"));
    const int i_lit = hcols.indexOf(QStringLiteral("literature_V_over_Vt"));
    const int i_sph = hcols.indexOf(QStringLiteral("sph_V_over_Vt"));
    if (i_d < 0 || i_lit < 0) continue;
    const QString litName = QStringLiteral("文献小轮 V/Vt");
    const QString sphName = QStringLiteral("计算小轮 V/Vt");
    if (!series.contains(litName)) series << litName;
    if (i_sph >= 0 && !series.contains(sphName)) series << sphName;
    while (!f.atEnd()) {
      const QString line = QString::fromUtf8(f.readLine()).trimmed();
      if (line.isEmpty()) continue;
      const QStringList cols = line.split(QLatin1Char(','));
      if (cols.size() <= std::max(i_d, i_lit)) continue;
      bool ok_d = false, ok_v = false;
      const double d = cols.at(i_d).toDouble(&ok_d);
      const double vlit = cols.at(i_lit).toDouble(&ok_v);
      if (ok_d && ok_v) buffered[litName].append(QPointF(d, vlit));
      if (i_sph >= 0 && cols.size() > i_sph) {
        bool ok_s = false;
        const double vs = cols.at(i_sph).toDouble(&ok_s);
        if (ok_d && ok_s) buffered[sphName].append(QPointF(d, vs));
      }
    }
    break;
  }

  if (series.isEmpty()) {
    if (post_curve_hint_)
      post_curve_hint_->setText(QStringLiteral(
          "目录中未找到 probes_timeseries.csv / monitor_timeseries.csv / "
          "pinion_vs_literature_curves.csv：\n%1")
                                    .arg(runDir));
    return;
  }

  post_curve_plot_->setSeriesNames(series);
  for (auto it = buffered.begin(); it != buffered.end(); ++it) {
    for (const QPointF &p : it.value()) post_curve_plot_->appendPoint(it.key(), p.x(), p.y());
  }
  post_curve_series_->blockSignals(true);
  post_curve_series_->clear();
  for (const QString &s : series) post_curve_series_->addItem(s, s);
  // Prefer FZG pinion SPH curve, then thermocouple
  int prefer = 0;
  for (int i = 0; i < series.size(); ++i) {
    if (series.at(i).contains(QStringLiteral("计算小轮"))) {
      prefer = i;
      break;
    }
  }
  if (prefer == 0) {
    for (int i = 0; i < series.size(); ++i) {
      if (series.at(i).contains(QStringLiteral("轴线 液面下7cm")) ||
          series.at(i).contains(QStringLiteral("热电偶")) ||
          series.at(i).contains(QStringLiteral("轴线 液面下2cm"))) {
        prefer = i;
        break;
      }
    }
  }
  post_curve_series_->setCurrentIndex(prefer);
  post_curve_series_->blockSignals(false);
  post_curve_plot_->setActiveSeries(post_curve_series_->currentData().toString());
  if (post_curve_hint_)
    post_curve_hint_->setText(QStringLiteral("已从 %1 加载 %2 条曲线。用下拉菜单切换。")
                                  .arg(runDir)
                                  .arg(series.size()));
}

void MainWindow::applyParamsToProject() {
  // 参数变更后需重新检查输入
  // validated_ok_ 由显式检查置位；此处不自动清除以免保存时误伤
  if (project_name_edit_) project_.setProjectName(project_name_edit_->text());
  if (isFrenchStirringValidation()) {
    if (top_backend_box_) project_.setBackend(top_backend_box_->currentData().toString());
    else if (backend_box_) project_.setBackend(backend_box_->currentData().toString());
    if (results_root_edit_) project_.setResultsRoot(results_root_edit_->text().trimmed());
    applyFrenchStirringParamsFromUi();
    return;
  }
  if (isValidationProject()) {
    // Do not overwrite validation argv / binary_key with product NC/stir fields.
    if (top_backend_box_) project_.setBackend(top_backend_box_->currentData().toString());
    else if (backend_box_) project_.setBackend(backend_box_->currentData().toString());
    if (results_root_edit_) project_.setResultsRoot(results_root_edit_->text().trimmed());
    return;
  }
  if (case_allows_stir_toggle_ && stir_box_) project_.setStirringEnabled(stir_box_->isChecked());
  else if (!case_allows_stir_toggle_) project_.setStirringEnabled(false);
  if (case_allows_stir_toggle_ && project_.stirringEnabled() && paddle_mode_box_)
    project_.setMechanicsMode(paddle_mode_box_->currentData().toString());
  project_.setMeltHeightM(melt_mm_->value() / 1000.0);
  project_.setTInitialK(t0_spin_->value());
  project_.setHeatingMode(heat_mode_->currentData().toString());
  if (cooling_mode_) project_.setThermalBoundaryMode(cooling_mode_->currentData().toString());
  if (h_side_spin_) project_.setThermalHSide(h_side_spin_->value());
  if (h_bottom_spin_) project_.setThermalHBottom(h_bottom_spin_->value());
  if (h_free_spin_) project_.setThermalHFree(h_free_spin_->value());
  if (emissivity_spin_) project_.setThermalEmissivity(emissivity_spin_->value());
  if (t_cool_spin_) project_.setThermalTCoolK(t_cool_spin_->value());
  project_.setMeltAbsorbedPowerW(power_kw_->value() * 1000.0);
  project_.setDpM(dp_mm_->value() / 1000.0);
  project_.setEndTimeS(end_spin_->value());
  project_.setOutputIntervalS(out_int_spin_->value());
  // Checkpoint / resume (product NC + rigid stir) → case.json run{}
  {
    QJsonObject root = project_.root();
    QJsonObject run = root.value(QStringLiteral("run")).toObject();
    if (write_checkpoints_box_) run.insert(QStringLiteral("write_checkpoints"), write_checkpoints_box_->isChecked());
    if (checkpoint_interval_spin_)
      run.insert(QStringLiteral("checkpoint_interval_s"), checkpoint_interval_spin_->value());
    if (restart_step_spin_) run.insert(QStringLiteral("restart_step"), restart_step_spin_->value());
    root.insert(QStringLiteral("run"), run);
    project_.setRoot(root);
  }
  if (results_root_edit_) project_.setResultsRoot(results_root_edit_->text().trimmed());
  if (top_backend_box_) project_.setBackend(top_backend_box_->currentData().toString());
  else project_.setBackend(backend_box_->currentData().toString());
  if (project_.stirringEnabled()) {
    project_.setRpm(rpm_spin_->value());
    project_.setPaddleLowestHeightM(paddle_h_mm_->value() / 1000.0);
    project_.setOmegaRampS(ramp_spin_->value());
    // Elastic heat path uses prescribed_volume_heat; rigid uses assumed_volumetric.
    if (paddle_mode_box_ && paddle_mode_box_->currentData().toString() == QStringLiteral("elastic_driven")) {
      if (heat_mode_->currentData().toString() == QStringLiteral("assumed_volumetric") ||
          heat_mode_->currentData().toString() == QStringLiteral("none"))
        project_.setHeatingMode(QStringLiteral("prescribed_volume_heat"));
      if (paddle_young_spin_) project_.setPaddleYoungsModulusPa(paddle_young_spin_->value());
    } else if (paddle_mode_box_ &&
               heat_mode_->currentData().toString() == QStringLiteral("prescribed_volume_heat")) {
      project_.setHeatingMode(QStringLiteral("assumed_volumetric"));
    }
  }
  if (display_dp_coil_mm_) project_.setDisplayDpCoilM(display_dp_coil_mm_->value() / 1000.0);
  if (display_dp_cooling_mm_) project_.setDisplayDpCoolingM(display_dp_cooling_mm_->value() / 1000.0);
  if (clamp_top_mm_) project_.setClampTopBandM(clamp_top_mm_->value() / 1000.0);
  if (auto_place_tc_) project_.setAutoPlaceThermocouple(auto_place_tc_->isChecked());
  if (tc_immerse_mm_) project_.setThermocoupleImmersionM(tc_immerse_mm_->value() / 1000.0);
  if (tc_x_mm_ && tc_y_mm_ && tc_z_mm_)
    project_.setThermocoupleOffsetM(tc_x_mm_->value() / 1000.0, tc_y_mm_->value() / 1000.0,
                                    tc_z_mm_->value() / 1000.0);
  if (paddle_x_mm_ && paddle_y_mm_ && paddle_z_mm_)
    project_.setPaddleOffsetM(paddle_x_mm_->value() / 1000.0, paddle_y_mm_->value() / 1000.0,
                              paddle_z_mm_->value() / 1000.0);
  project_.setSigma(sigma_spin_->value());
  project_.setMu(mu_spin_->value());
  if (sigma_model_) project_.setSigmaModel(sigma_model_->currentData().toString());
  if (sigma_csv_edit_) project_.setSigmaCsv(sigma_csv_edit_->text().trimmed());
  if (mu_model_) project_.setMuModel(mu_model_->currentData().toString());
  if (mu_csv_edit_) project_.setMuCsv(mu_csv_edit_->text().trimmed());
  project_.setRho(rho_spin_->value());
  project_.setCp(cp_spin_->value());
  project_.setConductivity(k_spin_->value());
  project_.setBeta(beta_spin_->value());
  if (buoyancy_model_box_) project_.setBuoyancyModel(buoyancy_model_box_->currentData().toString());
  if (paddle_constitutive_box_)
    project_.setPaddleConstitutive(paddle_constitutive_box_->currentData().toString());
  project_.setFrequencyHz(freq_spin_->value());
  project_.setCoilCurrentA(current_spin_->value());
  project_.setCrucibleGeomMode(crucible_mode_->currentData().toString());
  project_.setCrucibleInnerDiameterM(id_mm_->value() / 1000.0);
  project_.setRelaxSteps(relax_spin_->value());
  project_.setVtpEvery(vtp_every_spin_->value());
  project_.setHydroSettleS(hydro_spin_->value());
  if (hydro_u_quiet_spin_) project_.setHydroSettleUQuiet(hydro_u_quiet_spin_->value());
  if (hydro_quiet_steps_spin_) project_.setHydroSettleQuietSteps(hydro_quiet_steps_spin_->value());
  if (hydro_min_time_spin_) project_.setHydroSettleMinTimeS(hydro_min_time_spin_->value());
}

void MainWindow::saveConfig() {
  applyParamsToProject();
  QString err;
  if (!project_.save(&err)) {
    QMessageBox::warning(this, QStringLiteral("保存失败"), err);
    return;
  }
  onLogLine(QStringLiteral("已保存配置"));
  refreshUiFromProject();
}

bool MainWindow::runLocalValidation(QString *summary) {
  applyParamsToProject();
  if (project_name_edit_ && project_name_edit_->text().trimmed().isEmpty()) {
    if (summary) *summary = QStringLiteral("请填写项目名称");
    validated_ok_ = false;
    return false;
  }
  QString conflict;
  if (projectNamePathConflict(project_name_edit_->text().trimmed(), &conflict)) {
    if (summary)
      *summary = QStringLiteral("项目名称路径冲突：绝对路径已存在\n%1\n请更换项目名称。").arg(conflict);
    validated_ok_ = false;
    return false;
  }
  QString err;
  if (!project_.save(&err)) {
    if (summary) *summary = err;
    validated_ok_ = false;
    return false;
  }
  QProcess proc;
  proc.start(defaultSolverPath(), {QStringLiteral("validate"), QStringLiteral("--config"), project_.casePath()});
  if (!proc.waitForFinished(60000)) {
    proc.kill();
    if (summary) *summary = QStringLiteral("检查输入超时");
    validated_ok_ = false;
    return false;
  }
  const QByteArray out = proc.readAllStandardOutput() + proc.readAllStandardError();
  const auto doc = QJsonDocument::fromJson(out);
  if (!doc.isObject()) {
    if (summary) *summary = QStringLiteral("检查输入返回无法解析:\n%1").arg(QString::fromUtf8(out.left(500)));
    validated_ok_ = false;
    return false;
  }
  const auto o = doc.object();
  const bool ok = o.value(QStringLiteral("ok")).toBool(false);
  QStringList lines;
  for (const auto &v : o.value(QStringLiteral("issues")).toArray()) {
    const auto it = v.toObject();
    lines << QStringLiteral("[%1] %2: %3")
                 .arg(it.value(QStringLiteral("severity")).toString(),
                      it.value(QStringLiteral("code")).toString(),
                      it.value(QStringLiteral("message")).toString());
  }
  if (o.contains(QStringLiteral("estimated_particles")))
    lines << QStringLiteral("估计熔体粒子数 ≈ %1").arg(o.value(QStringLiteral("estimated_particles")).toDouble(), 0, 'g', 4);
  QString spacing_detail;
  if (last_measured_spacing_m_ > 0 && !checkParticleSpacingAgainstSetting(last_measured_spacing_m_, &spacing_detail)) {
    lines << QStringLiteral("[warning] PARTICLE_SPACING: %1").arg(spacing_detail);
  }
  if (summary) *summary = lines.isEmpty() ? QStringLiteral("通过") : lines.join(QLatin1Char('\n'));
  validated_ok_ = ok;
  return ok;
}

bool MainWindow::ensureValidatedOrWarn() {
  if (validated_ok_) return true;
  QMessageBox::warning(this, QStringLiteral("未检查输入"),
                       QStringLiteral("请先点击「检查输入」并通过后再继续（前处理生成粒子 / 计算页开始计算）。"));
  return false;
}

void MainWindow::validateProject() {
  if (project_.casePath().isEmpty()) return;
  applyParamsToProject();
  applyPrepareBodiesToProject();
  QString summary;
  const bool ok = runLocalValidation(&summary);
  if (ok) {
    prep_check_acked_ = true;
    statusBar()->showMessage(QStringLiteral("前处理检查通过"), 5000);
    showPrepSettingsSummary();
  } else {
    prep_check_acked_ = false;
    QMessageBox::warning(this, QStringLiteral("检查输入未通过"), summary);
    statusBar()->showMessage(QStringLiteral("检查输入未通过"), 8000);
  }
  if (prep_log_) appendPrepLog(QStringLiteral("[检查输入·前处理] %1").arg(ok ? QStringLiteral("通过") : QStringLiteral("未通过")));
}

void MainWindow::validateForRun() {
  if (project_.casePath().isEmpty()) return;
  applyParamsToProject();
  QString summary;
  const bool ok = runLocalValidation(&summary);
  if (ok) {
    run_check_acked_ = true;
    validated_ok_ = true;
    statusBar()->showMessage(QStringLiteral("计算前检查通过"), 5000);
    showRunSettingsSummary();
  } else {
    run_check_acked_ = false;
    QMessageBox::warning(this, QStringLiteral("检查输入未通过"), summary);
    statusBar()->showMessage(QStringLiteral("检查输入未通过"), 8000);
  }
  if (log_text_) log_text_->appendPlainText(QStringLiteral("[validate]\n%1").arg(summary));
}

void MainWindow::showPrepSettingsSummary() {
  applyParamsToProject();
  applyPrepareBodiesToProject();
  QStringList lines;
  lines << QStringLiteral("【前处理检查汇总】");
  lines << QStringLiteral("项目名称: %1").arg(project_name_edit_ ? project_name_edit_->text().trimmed() : QString());
  lines << QStringLiteral("工况: %1").arg(project_.stirringEnabled() ? QStringLiteral("机械搅拌") : QStringLiteral("自然对流"));
  lines << QStringLiteral("熔体液面高度: %1 mm").arg(melt_mm_ ? melt_mm_->value() : 0);
  lines << QStringLiteral("粒子间距 dp: %1 mm").arg(dp_mm_ ? dp_mm_->value() : 0);
  lines << QStringLiteral("松弛步数: %1").arg(relax_spin_ ? relax_spin_->value() : 0);
  lines << QStringLiteral("前处理松弛 VTP 间隔: %1 步（仅前处理，非结果帧）")
               .arg(vtp_every_spin_ ? vtp_every_spin_->value() : 0);
  if (display_dp_coil_mm_)
    lines << QStringLiteral("线圈粒子间距: %1 mm").arg(display_dp_coil_mm_->value());
  if (display_dp_cooling_mm_)
    lines << QStringLiteral("水冷壁粒子间距: %1 mm").arg(display_dp_cooling_mm_->value());
  if (project_.stirringEnabled()) {
    lines << QStringLiteral("桨偏心: X=%1 mm, Y=%2 mm")
                 .arg(project_.paddleOffsetXM() * 1000.0, 0, 'f', 1)
                 .arg(project_.paddleOffsetYM() * 1000.0, 0, 'f', 1);
  }
  const QStringList bodies = selectedPrepareBodies();
  lines << QStringLiteral("将生成粒子的对象: %1").arg(bodies.isEmpty() ? QStringLiteral("(未勾选)") : bodies.join(QLatin1Char(',')));
  if (project_.stirringEnabled()) {
    {
      const double melt = melt_mm_ ? melt_mm_->value() : 0;
      const double pbot = paddle_h_mm_ ? paddle_h_mm_->value() : 0;
      lines << QStringLiteral("搅拌: 开，转速 %1 rpm，桨底 %2 mm，浸深 %3 mm")
                .arg(rpm_spin_ ? rpm_spin_->value() : 0)
                .arg(pbot, 0, 'f', 1)
                .arg(melt - pbot, 0, 'f', 1);
    }
  } else {
    lines << QStringLiteral("搅拌: 关");
  }
  for (const auto &role : {QStringLiteral("crucible"), QStringLiteral("coil"), QStringLiteral("cooling_pipes"),
                           QStringLiteral("paddle"), QStringLiteral("thermocouple")}) {
    const QString stl = project_.roleStl(role);
    lines << QStringLiteral("几何 %1: %2").arg(role, stl.isEmpty() ? QStringLiteral("(缺失)") : QFileInfo(stl).fileName());
  }
  lines << QStringLiteral("case.json: %1").arg(project_.casePath());
  lines << QStringLiteral("说明: 通过后可「生成粒子」写出 Reload；再到计算页检查并开始计算。");

  QDialog dlg(this);
  dlg.setWindowTitle(QStringLiteral("前处理信息汇总"));
  dlg.resize(520, 460);
  auto *vl = new QVBoxLayout(&dlg);
  auto *hint = new QLabel(QStringLiteral("以下为前处理相关设置与几何/粒子生成信息，请确认。"));
  hint->setWordWrap(true);
  vl->addWidget(hint);
  auto *text = new QPlainTextEdit;
  text->setReadOnly(true);
  text->setPlainText(lines.join(QLatin1Char('\n')));
  vl->addWidget(text, 1);
  auto *bb = new QDialogButtonBox(QDialogButtonBox::Ok);
  vl->addWidget(bb);
  connect(bb, &QDialogButtonBox::accepted, &dlg, &QDialog::accept);
  dlg.exec();
}

void MainWindow::showRunSettingsSummary() {
  applyParamsToProject();
  QStringList lines;
  lines << QStringLiteral("【项目】%1").arg(project_name_edit_ ? project_name_edit_->text().trimmed() : project_.projectName());
  lines << QStringLiteral("【设备】%1").arg(top_backend_box_ ? top_backend_box_->currentText() : project_.backend());
  if (isFrenchStirringValidation()) {
    lines << QStringLiteral("【工况】冷坩埚搅拌 EM — 参数可改（专用二进制）");
    lines << QStringLiteral("结束时间: %1 s").arg(end_spin_ ? end_spin_->value() : 0);
    lines << QStringLiteral("吸收功率: %1 kW").arg(power_kw_ ? power_kw_->value() : 0);
    lines << QStringLiteral("频率: %1 Hz").arg(freq_spin_ ? freq_spin_->value() : 0);
    lines << QStringLiteral("转速: %1 rpm").arg(rpm_spin_ ? rpm_spin_->value() : 0);
    lines << QStringLiteral("h_side/bottom/free: %1 / %2 / %3 W/m²K")
                 .arg(h_side_spin_ ? h_side_spin_->value() : 0)
                 .arg(h_bottom_spin_ ? h_bottom_spin_->value() : 0)
                 .arg(h_free_spin_ ? h_free_spin_->value() : 0);
    lines << QStringLiteral("ε=%1  Tcool=%2 K")
                 .arg(emissivity_spin_ ? emissivity_spin_->value() : 0)
                 .arg(t_cool_spin_ ? t_cool_spin_->value() : 0);
    lines << QStringLiteral("粒子间距: %1 mm").arg(dp_mm_ ? dp_mm_->value() : 0);
    lines << QStringLiteral("状态记录间隔: %1 s").arg(out_int_spin_ ? out_int_spin_->value() : 0);
    lines << project_.acceptanceSummary();
    lines << QStringLiteral("case.json: %1").arg(project_.casePath());
  } else if (isValidationProject()) {
    lines << QStringLiteral("【工况】专项验证 — 出厂参数已锁定（一键运行）");
    lines << project_.acceptanceSummary();
    lines << QStringLiteral("case.json: %1").arg(project_.casePath());
  } else {
    lines << QStringLiteral("【工况】%1").arg(project_.stirringEnabled() ? QStringLiteral("机械搅拌") : QStringLiteral("自然对流"));
    lines << QStringLiteral("【加热】%1").arg(heat_mode_ ? heat_mode_->currentText() : project_.heatingMode());
    lines << QStringLiteral("【冷却边界】%1").arg(cooling_mode_ ? cooling_mode_->currentText() : project_.thermalBoundaryMode());
    if (cooling_mode_ && cooling_mode_->currentData().toString() == QStringLiteral("french_natural")) {
      lines << QStringLiteral("  h_side/bottom/free: %1 / %2 / %3 W/m²K")
                   .arg(h_side_spin_ ? h_side_spin_->value() : 0)
                   .arg(h_bottom_spin_ ? h_bottom_spin_->value() : 0)
                   .arg(h_free_spin_ ? h_free_spin_->value() : 0);
      lines << QStringLiteral("  ε=%1  Tcool=%2 K")
                   .arg(emissivity_spin_ ? emissivity_spin_->value() : 0)
                   .arg(t_cool_spin_ ? t_cool_spin_->value() : 0);
    }
    lines << QStringLiteral("熔体液面高度: %1 mm").arg(melt_mm_ ? melt_mm_->value() : 0);
    lines << QStringLiteral("初始温度: %1 K").arg(t0_spin_ ? t0_spin_->value() : 0);
    lines << QStringLiteral("功率: %1 kW").arg(power_kw_ ? power_kw_->value() : 0);
    lines << QStringLiteral("粒子间距: %1 mm").arg(dp_mm_ ? dp_mm_->value() : 0);
    lines << QStringLiteral("结束时间: %1 s").arg(end_spin_ ? end_spin_->value() : 0);
    lines << QStringLiteral("后处理帧间隔: %1 s").arg(out_int_spin_ ? out_int_spin_->value() : 0);
    lines << QStringLiteral("静水沉降上限: %1 s").arg(hydro_spin_ ? hydro_spin_->value() : 0);
    lines << QStringLiteral("沉降 U_quiet: %1 m/s").arg(hydro_u_quiet_spin_ ? hydro_u_quiet_spin_->value() : 0, 0, 'g', 4);
    lines << QStringLiteral("沉降安静步数: %1").arg(hydro_quiet_steps_spin_ ? hydro_quiet_steps_spin_->value() : 0);
    lines << QStringLiteral("沉降最短时间: %1 s").arg(hydro_min_time_spin_ ? hydro_min_time_spin_->value() : 0);
    if (project_.stirringEnabled()) {
      lines << QStringLiteral("转速: %1 rpm").arg(rpm_spin_ ? rpm_spin_->value() : 0);
      {
        const double melt = melt_mm_ ? melt_mm_->value() : 0;
        const double pbot = paddle_h_mm_ ? paddle_h_mm_->value() : 0;
        lines << QStringLiteral("桨底高度: %1 mm；浸深: %2 mm").arg(pbot, 0, 'f', 1).arg(melt - pbot, 0, 'f', 1);
      }
    }
    lines << QStringLiteral("密度 ρ: %1").arg(rho_spin_ ? rho_spin_->value() : 0);
    lines << QStringLiteral("粘度 μ: %1").arg(mu_spin_ ? mu_spin_->value() : 0);
    lines << QStringLiteral("比热 cp: %1").arg(cp_spin_ ? cp_spin_->value() : 0);
    lines << QStringLiteral("导热 k: %1").arg(k_spin_ ? k_spin_->value() : 0);
    lines << QStringLiteral("电导率 σ: %1").arg(sigma_spin_ ? sigma_spin_->value() : 0);
    lines << QStringLiteral("频率: %1 Hz").arg(freq_spin_ ? freq_spin_->value() : 0);
    lines << QStringLiteral("电流: %1 A").arg(current_spin_ ? current_spin_->value() : 0);
    lines << QStringLiteral("松弛步数: %1").arg(relax_spin_ ? relax_spin_->value() : 0);
    lines << QStringLiteral("前处理松弛 VTP: 每 %1 步（仅前处理）").arg(vtp_every_spin_ ? vtp_every_spin_->value() : 0);
    lines << QStringLiteral("冷却边界: %1").arg(cooling_mode_ ? cooling_mode_->currentText() : QString());
    const QString reload = latestPreparedReloadDir();
    lines << QStringLiteral("Reload 目录: %1").arg(reload.isEmpty() ? QStringLiteral("(未找到，请先生成粒子)") : reload);
    lines << QStringLiteral("case.json: %1").arg(project_.casePath());
  }

  QDialog dlg(this);
  dlg.setWindowTitle(isFrenchStirringValidation()
                         ? QStringLiteral("冷坩埚搅拌 EM 参数")
                         : (isValidationProject() ? QStringLiteral("专项算例出厂参数")
                                                  : QStringLiteral("当前设置汇总")));
  dlg.resize(560, 520);
  auto *vl = new QVBoxLayout(&dlg);
  auto *hint = new QLabel(isFrenchStirringValidation()
                              ? QStringLiteral("可改运行时长、换热、功率、频率、转速等；开始计算时写入本算例 argv。")
                              : (isValidationProject()
                                     ? QStringLiteral("本算例参数已出厂锁定，甲方无需修改。确认设备后即可开始计算。")
                                     : QStringLiteral("以下为即将用于计算的全部关键设置，请确认无误。")));
  hint->setWordWrap(true);
  vl->addWidget(hint);
  auto *text = new QPlainTextEdit;
  text->setReadOnly(true);
  text->setPlainText(lines.join(QChar('\n')));
  vl->addWidget(text, 1);
  auto *bb = new QDialogButtonBox(QDialogButtonBox::Ok);
  vl->addWidget(bb);
  connect(bb, &QDialogButtonBox::accepted, &dlg, &QDialog::accept);
  dlg.exec();
}

void MainWindow::openSecondaryDevDialog() {
  SecondaryDevDialog dlg(solver_.solverPath(), this);
  dlg.exec();
}

void MainWindow::changeAccessPassword() {
  if (!AuthStore::hasAnyUser()) {
    PasswordDialog dlg(PasswordDialog::BootstrapAdmin, this);
    if (dlg.exec() == QDialog::Accepted) refreshSessionUi();
    return;
  }
  if (AuthStore::currentIsAdmin()) {
    QMessageBox box(this);
    box.setWindowTitle(QStringLiteral("账号与权限"));
    box.setText(QStringLiteral("当前：%1（管理员）").arg(AuthStore::currentUsername()));
    auto *manage = box.addButton(QStringLiteral("用户管理…"), QMessageBox::AcceptRole);
    auto *mine = box.addButton(QStringLiteral("修改我的密码…"), QMessageBox::ActionRole);
    box.addButton(QMessageBox::Cancel);
    box.exec();
    if (box.clickedButton() == manage) {
      PasswordDialog dlg(PasswordDialog::ManageUsers, this);
      dlg.exec();
      refreshSessionUi();
    } else if (box.clickedButton() == mine) {
      PasswordDialog dlg(PasswordDialog::ChangeOwnPassword, this);
      dlg.exec();
    }
    return;
  }
  // 普通用户或未登录会话（理论上启用后必登录）
  PasswordDialog dlg(PasswordDialog::ChangeOwnPassword, this);
  dlg.exec();
}

void MainWindow::refreshSessionUi() {
  const QString user = AuthStore::currentUsername();
  const QString role = AuthStore::currentRole();
  if (status_user_) {
    if (user.isEmpty()) {
      status_user_->setText(AuthStore::hasAnyUser() ? QStringLiteral("用户: 未登录")
                                                    : QStringLiteral("用户: 未启用登录"));
    } else {
      status_user_->setText(
          QStringLiteral("用户: %1（%2）").arg(user, AuthStore::roleLabel(role)));
    }
  }
  if (pwd_btn_) {
    if (!AuthStore::hasAnyUser())
      pwd_btn_->setText(QStringLiteral("启用登录（创建管理员）…"));
    else if (AuthStore::currentIsAdmin())
      pwd_btn_->setText(QStringLiteral("账号与权限（管理）…"));
    else
      pwd_btn_->setText(QStringLiteral("修改我的密码…"));
  }
}

void MainWindow::rescalePostLegendCurrent() {
  if (!view_post_ || post_color_field_.isEmpty()) {
    QMessageBox::information(this, QStringLiteral("色标"), QStringLiteral("请先选择着色场。"));
    return;
  }
  view_post_->rescaleLegendToData();
  post_legend_min_ = view_post_->legendMin();
  post_legend_max_ = view_post_->legendMax();
  post_legend_locked_ = true;
  view_post_->setLegendRange(post_legend_min_, post_legend_max_);
  statusBar()->showMessage(
      QStringLiteral("色标已按当前帧锁定: [%1, %2]").arg(post_legend_min_, 0, 'g', 4).arg(post_legend_max_, 0, 'g', 4),
      5000);
}

void MainWindow::rescalePostLegendAllFrames() {
  if (post_frames_.isEmpty() || post_color_field_.isEmpty()) {
    QMessageBox::information(this, QStringLiteral("色标"), QStringLiteral("请先刷新帧列表并选择着色场。"));
    return;
  }
  setBusyProgress(true, QStringLiteral("扫描全部帧色标…"), 0);
  QApplication::setOverrideCursor(Qt::WaitCursor);
  double gmin = 0, gmax = 1;
  const bool ok = view_post_->fieldRangeOverFiles(
      post_frames_, post_color_field_, &gmin, &gmax, [this](int done, int total) {
        const int pct = total > 0 ? int(100.0 * done / total) : 0;
        setBusyProgress(true, QStringLiteral("扫描全部帧色标 %1/%2").arg(done).arg(total), pct);
        QApplication::processEvents(QEventLoop::ExcludeUserInputEvents);
      });
  QApplication::restoreOverrideCursor();
  setBusyProgress(false);
  if (!ok) {
    QMessageBox::warning(this, QStringLiteral("色标"),
                         QStringLiteral("未能从全部帧读取场「%1」的有效范围。").arg(post_color_field_));
    return;
  }
  post_legend_locked_ = true;
  post_legend_min_ = gmin;
  post_legend_max_ = gmax;
  view_post_->setLegendRange(gmin, gmax);
  statusBar()->showMessage(
      QStringLiteral("色标已按全部帧锁定: [%1, %2]").arg(gmin, 0, 'g', 4).arg(gmax, 0, 'g', 4), 6000);
}

void MainWindow::applyPrepareBodiesToProject() {
  const QStringList bodies = selectedPrepareBodies();
  auto root = project_.root();
  auto numerics = root.value(QStringLiteral("numerics")).toObject();
  QJsonArray arr;
  for (const auto &b : bodies) arr.append(b);
  numerics.insert(QStringLiteral("prepare_bodies"), arr);
  numerics.insert(QStringLiteral("relax_steps"), relax_spin_->value());
  numerics.insert(QStringLiteral("relax_vtp_every"), vtp_every_spin_->value());
  root.insert(QStringLiteral("numerics"), numerics);
  project_.setRoot(root);
}

QStringList MainWindow::selectedPrepareBodies() const {
  QStringList out;
  if (!body_gen_tree_) return out;
  for (int i = 0; i < body_gen_tree_->topLevelItemCount(); ++i) {
    auto *it = body_gen_tree_->topLevelItem(i);
    if (!it || !(it->flags() & Qt::ItemIsEnabled)) continue;
    if (it->checkState(0) != Qt::Checked) continue;
    out << it->data(0, Qt::UserRole).toString();
  }
  return out;
}

void MainWindow::prepareParticles() {
  if (project_.casePath().isEmpty()) return;
  applyParamsToProject();
  if (isValidationProject()) {
    QString summary;
    if (!runLocalValidation(&summary)) {
      QMessageBox::warning(this, QStringLiteral("检查未通过"), summary);
      return;
    }
    if (top_backend_box_) {
      project_.setBackend(top_backend_box_->currentData().toString());
      syncBackendBoxes(project_.backend());
    }
    QDir().mkpath(projectPreparedDir());
    if (prep_log_) prep_log_->clear();
    appendPrepLog(QStringLiteral("算例：写入 prepared stub（跳过松弛 / Reload）"));
    awaiting_prepare_ = true;
    awaiting_run_ = false;
    setBusy(true);
    solver_.prepare(project_.casePath(), projectPreparedDir());
    return;
  }
  applyPrepareBodiesToProject();
  if (!prep_check_acked_) {
    showPrepSettingsSummary();
    const auto ans = QMessageBox::question(this, QStringLiteral("生成粒子"),
                                           QStringLiteral("尚未在前处理点击「检查输入」。确认按当前设置生成粒子？"),
                                           QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes);
    if (ans != QMessageBox::Yes) return;
    QString summary;
    if (!runLocalValidation(&summary)) {
      QMessageBox::warning(this, QStringLiteral("检查未通过"), summary);
      return;
    }
    prep_check_acked_ = true;
  }
  const QStringList bodies = selectedPrepareBodies();
  if (bodies.isEmpty()) {
    QMessageBox::warning(this, QStringLiteral("未勾选"),
                         QStringLiteral("请至少勾选一个对象（熔体/桨/壁/线圈/水冷壁）。"));
    return;
  }
  if (top_backend_box_) {
    project_.setBackend(top_backend_box_->currentData().toString());
    syncBackendBoxes(project_.backend());
  }
  project_.save(nullptr);
  QDir().mkpath(projectPreparedDir());
  if (prep_log_) prep_log_->clear();
  appendPrepLog(QStringLiteral("开始生成粒子 bodies=%1 dp=%2 mm relax_steps=%3")
                    .arg(bodies.join(QLatin1Char(',')))
                    .arg(dp_mm_->value(), 0, 'f', 2)
                    .arg(relax_spin_->value()));
  awaiting_prepare_ = true;
  awaiting_run_ = false;
  setBusy(true);
  main_tabs_->setCurrentIndex(0);
  solver_.prepare(project_.casePath(), projectPreparedDir());
}

void MainWindow::importExistingParticles() {
  const QString path = QFileDialog::getOpenFileName(
      this, QStringLiteral("导入已有粒子 VTP"), project_.projectDir(),
      QStringLiteral("VTP (*.vtp);;All (*)"));
  if (path.isEmpty()) return;
  view_mode_->setCurrentIndex(1);
  view_pre_->clearParticles();
  view_pre_->loadParticles(path, QFileInfo(path).fileName());
  const double spacing = view_pre_->estimateParticleSpacing();
  const int n = view_pre_->particleCount();
  onParticleStats(n, spacing);
  // Suggest display radius ~ 0.5 * spacing, but keep user control
  if (spacing > 0) {
    const double suggest = 0.75 * spacing;  // softer Gaussian fill, closer to ParaView default look
    radius_spin_->setValue(suggest);
    view_pre_->setParticleRadius(suggest);
    warnIfRadiusConflicts(spacing, true);
  } else {
    QMessageBox::warning(this, QStringLiteral("粒子间距"),
                         QStringLiteral("无法从导入文件估计粒子间距，请人工核对与 dp 设置是否一致。"));
  }
  view_pre_->resetCamera();
  appendPrepLog(QStringLiteral("已导入粒子: %1").arg(path));
}

void MainWindow::appendPrepLog(const QString &line) {
  if (prep_log_) prep_log_->appendPlainText(line);
}

void MainWindow::refreshParticleInfoLabel() {
  if (!particle_info_ || !view_pre_) return;
  const auto counts = view_pre_->particleCounts();
  if (counts.isEmpty()) {
    particle_info_->setText(QStringLiteral("粒子: 未加载"));
    return;
  }
  // Prefer user-memory checks (mode may temporarily uncheck STL in tree)
  QSet<QString> visible_names;
  bool any_particle_item = false;
  if (geom_tree_) {
    for (int i = 0; i < geom_tree_->topLevelItemCount(); ++i) {
      auto *top = geom_tree_->topLevelItem(i);
      if (!top) continue;
      if (top->data(0, Qt::UserRole + 1).toString() == QStringLiteral("particles_group")) {
        for (int j = 0; j < top->childCount(); ++j) {
          auto *ch = top->child(j);
          any_particle_item = true;
          const QString pn = ch->data(0, Qt::UserRole).toString();
          const bool want = pre_geom_user_check_.value(QStringLiteral("p:") + pn,
                                                      ch->checkState(0) == Qt::Checked);
          if (want && pre_display_mode_ != 0) visible_names.insert(pn);
        }
      }
    }
  }
  if (!any_particle_item) {
    for (const auto &p : counts) visible_names.insert(p.first);
  }

  auto is_coil_cooling = [](const QString &name) {
    const QString l = name.toLower();
    return l.contains(QStringLiteral("coil")) || l.contains(QStringLiteral("cooling")) ||
           l.startsWith(QStringLiteral("display_"));
  };

  int shown = 0;
  int solver_total = 0;
  int aux_total = 0;
  QStringList lines;
  lines << QStringLiteral("粒子数（按体）:");
  for (const auto &p : counts) {
    const bool aux = is_coil_cooling(p.first);
    if (aux) aux_total += p.second;
    else solver_total += p.second;
    const bool on = visible_names.contains(p.first);
    if (on) shown += p.second;
    lines << QStringLiteral("  %1: %2%3")
                 .arg(p.first)
                 .arg(p.second)
                 .arg(on ? QString() : QStringLiteral(" (隐藏)"));
  }
  lines << QStringLiteral("勾选显示合计: %1").arg(shown);
  lines << QStringLiteral("求解体合计: %1").arg(solver_total);
  if (aux_total > 0) lines << QStringLiteral("线圈/水冷壁合计: %1").arg(aux_total);
  const double r = radius_spin_ ? radius_spin_->value() : 0.0;
  lines << QStringLiteral("显示半径: %1 mm（对所有已加载粒子层生效）").arg(r * 1000.0, 0, 'f', 3);
  if (dp_mm_) lines << QStringLiteral("熔体求解间距 dp: %1 mm").arg(dp_mm_->value(), 0, 'f', 2);
  if (last_measured_spacing_m_ > 0)
    lines << QStringLiteral("测量间距（仅求解体）: %1 mm").arg(last_measured_spacing_m_ * 1000.0, 0, 'f', 3);
  if (display_dp_coil_mm_)
    lines << QStringLiteral("线圈粒子间距: %1 mm").arg(display_dp_coil_mm_->value(), 0, 'f', 2);
  if (display_dp_cooling_mm_)
    lines << QStringLiteral("水冷壁粒子间距: %1 mm").arg(display_dp_cooling_mm_->value(), 0, 'f', 2);
  particle_info_->setText(lines.join(QLatin1Char('\n')));
}

void MainWindow::warnIfRadiusConflicts(double spacing_m, bool force_dialog) {
  if (spacing_m > 0) last_measured_spacing_m_ = spacing_m;
  refreshParticleInfoLabel();
  QString detail;
  if (!checkParticleSpacingAgainstSetting(spacing_m, &detail)) {
    QMessageBox::warning(this, QStringLiteral("粒子间距不一致"), detail);
  } else if (force_dialog && spacing_m > 0 && dp_mm_) {
    QMessageBox::information(
        this, QStringLiteral("粒子间距核对"),
        QStringLiteral("导入/测量粒子间距 ≈ %1 mm\n当前设置熔体粒子间距 dp = %2 mm\n二者一致（相对偏差 ≤ 15%）。")
            .arg(spacing_m * 1000.0, 0, 'f', 3)
            .arg(dp_mm_->value(), 0, 'f', 2));
  }
}

bool MainWindow::checkParticleSpacingAgainstSetting(double spacing_m, QString *detail) const {
  if (spacing_m <= 0 || !dp_mm_) return true;
  const double set_m = dp_mm_->value() / 1000.0;
  if (set_m <= 0) return true;
  const double rel = std::abs(spacing_m - set_m) / set_m;
  if (rel <= 0.15) return true;
  if (detail) {
    *detail = QStringLiteral("测量粒子间距 ≈ %1 mm，与设置的熔体粒子间距 dp=%2 mm 相差约 %3%。\n"
                             "导入粒子时请特别核对：显示/导入的粒子来自文件实际间距，而计算将按当前 dp 设置（或已有 Reload）进行。\n"
                             "若要用导入粒子参与计算，请把 dp 改成与文件一致，或重新按当前 dp 生成粒子。")
                  .arg(spacing_m * 1000.0, 0, 'f', 3)
                  .arg(dp_mm_->value(), 0, 'f', 2)
                  .arg(rel * 100.0, 0, 'f', 1);
  }
  return false;
}

void MainWindow::onParticleStats(int count, double spacing_m) {
  Q_UNUSED(count);
  if (spacing_m > 0) last_measured_spacing_m_ = spacing_m;
  refreshParticleInfoLabel();
}

void MainWindow::showPreparedParticles() {
  const QString prep = latestPreparedDir();
  if (prep.isEmpty()) {
    appendPrepLog(QStringLiteral("未找到 prepared 目录"));
    return;
  }
  QFile meta_f(QDir(prep).filePath(QStringLiteral("prepared.json")));
  double dp_m = dp_mm_->value() / 1000.0;
  QJsonArray particle_meta;
  if (meta_f.open(QIODevice::ReadOnly)) {
    const auto o = QJsonDocument::fromJson(meta_f.readAll()).object();
    dp_m = o.value(QStringLiteral("dp_m")).toDouble(dp_m);
    particle_meta = o.value(QStringLiteral("particles")).toArray();
    appendPrepLog(QStringLiteral("prepared=%1 dp_m=%2 particles=%3")
                      .arg(prep)
                      .arg(dp_m)
                      .arg(particle_meta.size()));
  }
  const QString particles_dir = QDir(prep).filePath(QStringLiteral("particles"));
  pre_display_mode_ = 1;
  if (view_mode_) {
    view_mode_->blockSignals(true);
    view_mode_->setCurrentIndex(1);
    view_mode_->blockSignals(false);
  }
  view_pre_->clearParticles();
  QDir dir(particles_dir);
  auto vtps = dir.entryList(QStringList() << QStringLiteral("*.vtp"), QDir::Files, QDir::Name);
  if (vtps.isEmpty()) {
    appendPrepLog(QStringLiteral("particles/ 下无 VTP，尝试 reload 旁路…"));
  }
  for (const auto &name : vtps) {
    view_pre_->loadParticles(dir.filePath(name), name);
  }
  geom_tree_->blockSignals(true);
  QList<QTreeWidgetItem *> stale;
  for (int i = 0; i < geom_tree_->topLevelItemCount(); ++i) {
    auto *it = geom_tree_->topLevelItem(i);
    if (it && it->data(0, Qt::UserRole + 1).toString() == QStringLiteral("particles_group")) stale << it;
  }
  for (auto *it : stale) delete it;
  if (!vtps.isEmpty()) {
    auto *group = new QTreeWidgetItem(geom_tree_);
    group->setText(0, QStringLiteral("粒子层（勾选=显示）"));
    group->setText(1, QStringLiteral("%1 个").arg(vtps.size()));
    group->setFlags(group->flags() | Qt::ItemIsUserCheckable);
    group->setCheckState(0, Qt::Checked);
    group->setData(0, Qt::UserRole, QStringLiteral("__particles_group__"));
    group->setData(0, Qt::UserRole + 1, QStringLiteral("particles_group"));
    group->setExpanded(true);
    int group_checked = 0;
    for (const auto &name : vtps) {
      auto *pit = new QTreeWidgetItem(group);
      pit->setFlags(pit->flags() | Qt::ItemIsUserCheckable);
      const bool want = pre_geom_user_check_.value(QStringLiteral("p:") + name, true);
      pit->setCheckState(0, want ? Qt::Checked : Qt::Unchecked);
      if (want) ++group_checked;
      QString label = name;
      bool display_only = name.startsWith(QStringLiteral("Display_"));
      for (const auto &v : particle_meta) {
        const auto om = v.toObject();
        if (om.value(QStringLiteral("file")).toString() == name) {
          display_only = om.value(QStringLiteral("display_only")).toBool(display_only);
          const QString role = om.value(QStringLiteral("role")).toString();
          const int n = om.value(QStringLiteral("n_points")).toInt();
          if (display_only) {
            label = QStringLiteral("%1 粒子").arg(role.isEmpty() ? name : role);
          } else {
            const QString body = om.value(QStringLiteral("body")).toString(name);
            if (body.contains(QStringLiteral("Glass"), Qt::CaseInsensitive) ||
                body.contains(QStringLiteral("Melt"), Qt::CaseInsensitive))
              label = QStringLiteral("熔体计算域 %1（求解粒子）").arg(body);
            else
              label = QStringLiteral("%1 求解粒子").arg(body);
          }
          pit->setText(1, n > 0 ? QStringLiteral("n=%1").arg(n) : name);
          break;
        }
      }
      if (pit->text(1).isEmpty()) pit->setText(1, name);
      pit->setText(0, label);
      pit->setData(0, Qt::UserRole, name);
      pit->setData(0, Qt::UserRole + 1, QStringLiteral("particle"));
    }
    group->setCheckState(0, group_checked > 0 ? Qt::Checked : Qt::Unchecked);
  }
  geom_tree_->blockSignals(false);
  applyPreGeomTreeChecksForMode();

  if (!vtps.isEmpty()) {
    const double spacing = view_pre_->estimateParticleSpacing();
    const double suggest = spacing > 0 ? 0.75 * spacing : 0.75 * dp_m;
    radius_spin_->blockSignals(true);
    radius_spin_->setValue(suggest);
    radius_spin_->blockSignals(false);
    view_pre_->setParticleRadius(suggest);
    // prepared.json dp vs UI dp
    if (dp_mm_ && dp_m > 0) {
      const double set_m = dp_mm_->value() / 1000.0;
      if (set_m > 0 && std::abs(dp_m - set_m) / set_m > 0.15) {
        QMessageBox::warning(
            this, QStringLiteral("粒子间距不一致"),
            QStringLiteral("prepared 记录的 dp=%1 mm，与当前设置 dp=%2 mm 不一致。\n计算将按当前 case 设置；显示粒子来自已生成文件。")
                .arg(dp_m * 1000.0, 0, 'f', 3)
                .arg(dp_mm_->value(), 0, 'f', 2));
      }
    }
    warnIfRadiusConflicts(spacing > 0 ? spacing : dp_m, false);
    view_pre_->resetCamera();
    appendPrepLog(QStringLiteral("已加载 %1 个粒子体；左侧「粒子层」可单独取消勾选隐藏。")
                      .arg(vtps.size()));
    refreshParticleInfoLabel();
    if (view_run_) {
      view_run_->clearAll();
      for (const auto &c : kColors) {
        const QString role = QString::fromUtf8(c.role);
        const QString gp = project_.roleStl(role);
        if (gp.isEmpty() || !QFileInfo::exists(gp)) continue;
        if (!project_.stirringEnabled() && role.startsWith(QStringLiteral("paddle"))) continue;
        view_run_->loadGeometry(gp, role, c.r, c.g, c.b, c.a);
      }
      for (const auto &name : vtps) view_run_->loadParticles(dir.filePath(name), name);
      view_run_->setParticleRadius(suggest);
      view_run_->resetCamera();
      // load 发生在 applyPreGeomTreeChecksForMode 之后，须再同步一次可见性
      syncGeomTreeVisibilityToView();
    }
  } else {
    appendPrepLog(QStringLiteral("未能加载粒子 VTP；请查看预处理日志是否 relax 成功。"));
  }
}

QString MainWindow::latestPreparedDir() const {
  const QString prep = projectPreparedDir();
  const QString latest = QDir(prep).filePath(QStringLiteral("latest"));
  if (QFileInfo::exists(latest)) {
    QFile f(latest);
    if (f.open(QIODevice::ReadOnly)) {
      const QString fp = QString::fromUtf8(f.readAll()).trimmed();
      const QString cand = QDir(prep).filePath(fp);
      if (QDir(cand).exists()) return cand;
    }
  }
  const auto dirs = QDir(prep).entryList(QDir::Dirs | QDir::NoDotAndDotDot, QDir::Time);
  if (!dirs.isEmpty()) return QDir(prep).filePath(dirs.first());
  return {};
}

void MainWindow::syncBackendBoxes(const QString &backend) {
  auto sync = [&](QComboBox *box) {
    if (!box) return;
    const int i = box->findData(backend);
    if (i < 0) return;
    box->blockSignals(true);
    box->setCurrentIndex(i);
    box->blockSignals(false);
  };
  sync(top_backend_box_);
  sync(backend_box_);
  sync(run_backend_box_);
}

bool MainWindow::ensureGpuAvailableOrWarn() {
  if (gpu_availability_checked_ && !gpu_available_) {
    QMessageBox::critical(
        this, QStringLiteral("无可用 GPU"),
        QStringLiteral("当前选择了 GPU，但本机未检测到 CUDA GPU（sycl-ls / nvidia-smi）。\n"
                       "请改选顶部「计算设备」为 CPU，或修复驱动/ONEAPI 后再试。\n"
                       "不会静默改用 CPU。"));
    return false;
  }
  QProcess ls;
  ls.start(QStringLiteral("sycl-ls"), QStringList());
  if (!ls.waitForFinished(8000)) {
    ls.kill();
  }
  const QString out = QString::fromUtf8(ls.readAllStandardOutput() + ls.readAllStandardError()).toLower();
  bool ok = out.contains(QStringLiteral("cuda")) && out.contains(QStringLiteral("gpu"));
  if (!ok) {
    QProcess nv;
    nv.start(QStringLiteral("nvidia-smi"), QStringList{QStringLiteral("-L")});
    if (nv.waitForFinished(5000)) {
      const QString nvout = QString::fromUtf8(nv.readAllStandardOutput());
      ok = nv.exitCode() == 0 && nvout.contains(QStringLiteral("GPU"));
    }
  }
  gpu_availability_checked_ = true;
  gpu_available_ = ok;
  if (!ok) {
    QMessageBox::critical(
        this, QStringLiteral("无可用 GPU"),
        QStringLiteral("当前选择了 GPU，但本机未检测到 CUDA GPU。\n"
                       "请改选顶部「计算设备」为 CPU (SYCL OpenCL)，或修复 NVIDIA 驱动 / oneAPI 后再试。\n"
                       "软件不会静默回退到 CPU。"));
    return false;
  }
  return true;
}

void MainWindow::onTopBackendChanged(int) {
  if (!top_backend_box_) return;
  const QString be = top_backend_box_->currentData().toString();
  syncBackendBoxes(be);
  project_.setBackend(be);
  gpu_availability_checked_ = false;
  if (be == QStringLiteral("nvidia_sycl_gpu") && !ensureGpuAvailableOrWarn()) {
    // keep selection (user asked to error, not auto-switch); status hint only
    statusBar()->showMessage(QStringLiteral("GPU 不可用：开始计算前仍会拦截"), 8000);
  } else {
    statusBar()->showMessage(QStringLiteral("计算设备: %1").arg(top_backend_box_->currentText()), 4000);
  }
}

void MainWindow::clearRunMonitors() {
  if (timestep_table_) timestep_table_->setRowCount(0);
  if (timestep_console_) timestep_console_->clear();
  if (monitor_text_) monitor_text_->clear();
  if (monitor_plot_) monitor_plot_->clear();
  if (monitor_plot_) {
    monitor_plot_->setSeriesNames({QStringLiteral("U_max"), QStringLiteral("T_mean"), QStringLiteral("dT"),
                                   QStringLiteral("residual"), QStringLiteral("Qmax"), QStringLiteral("err_Qmax")});
    if (monitor_series_box_) monitor_plot_->setActiveSeries(monitor_series_box_->currentData().toString());
  }
  if (log_text_) log_text_->clear();
  if (live_t_) live_t_->setText(QStringLiteral("t: —"));
  if (live_n_) live_n_->setText(QStringLiteral("N: —"));
  if (live_dt_) live_dt_->setText(QStringLiteral("dt: —"));
  if (live_umax_) live_umax_->setText(QStringLiteral("U_max: —"));
  if (live_wall_) live_wall_->setText(QStringLiteral("wall: —"));
  if (live_res_) live_res_->setText(QStringLiteral("res: —"));
  statusBar()->showMessage(QStringLiteral("已清空时间步 / 日志 / 监控"), 3000);
}

void MainWindow::pickExistingCheckpoint() {
  if (project_.projectDir().isEmpty()) {
    QMessageBox::information(this, QStringLiteral("选择断点"), QStringLiteral("请先打开项目 / case.json。"));
    return;
  }
  QStringList roots;
  const QString custom = project_.resultsRoot().trimmed();
  if (!custom.isEmpty()) roots << custom;
  roots << QDir(project_.projectDir()).filePath(QStringLiteral("runs"));

  struct Row {
    qint64 step = 0;
    double t = -1.0;
    QString run_id;
    QString path;
  };
  QList<Row> rows;
  const QRegularExpression re(QStringLiteral("^Restart_(\\d+)\\.xml$"));
  for (const QString &root : roots) {
    QDir root_dir(root);
    if (!root_dir.exists()) continue;
    const auto run_dirs = root_dir.entryList(QDir::Dirs | QDir::NoDotAndDotDot, QDir::Name | QDir::Reversed);
    for (const QString &run_id : run_dirs) {
      const QStringList ckpt_dirs = {
          root_dir.filePath(run_id + QStringLiteral("/restart")),
          root_dir.filePath(run_id + QStringLiteral("/solver_out/restart")),
      };
      for (const QString &ckpt_dir : ckpt_dirs) {
        QDir d(ckpt_dir);
        if (!d.exists()) continue;
        const auto files = d.entryList({QStringLiteral("Restart_*.xml")}, QDir::Files, QDir::Name);
        for (const QString &fn : files) {
          const auto m = re.match(fn);
          if (!m.hasMatch()) continue;
          Row r;
          r.step = m.captured(1).toLongLong();
          r.run_id = run_id;
          r.path = d.filePath(fn);
          QFile f(r.path);
          if (f.open(QIODevice::ReadOnly)) {
            const QByteArray head = f.read(4096);
            const QRegularExpression tre(QStringLiteral("restart_time\\s*=\\s*\"([^\"]+)\""));
            const auto tm = tre.match(QString::fromUtf8(head));
            if (tm.hasMatch()) r.t = tm.captured(1).toDouble();
          }
          rows.push_back(r);
        }
      }
    }
  }
  if (rows.isEmpty()) {
    QMessageBox::information(
        this, QStringLiteral("选择断点"),
        QStringLiteral("未在 runs/ 下找到 Restart_*.xml。\n"
                       "请先勾选「写入断点」、设好「断点间隔（物理时间）」并完成至少一段计算。"));
    return;
  }
  std::sort(rows.begin(), rows.end(), [](const Row &a, const Row &b) {
    if (a.step != b.step) return a.step > b.step;
    return a.run_id > b.run_id;
  });

  QDialog dlg(this);
  dlg.setWindowTitle(QStringLiteral("选择已有断点"));
  dlg.resize(640, 420);
  auto *vl = new QVBoxLayout(&dlg);
  vl->addWidget(new QLabel(QStringLiteral("按步号从新到旧排列。选中后点确定，将填入「续算步号」。")));
  auto *list = new QListWidget;
  for (const Row &r : rows) {
    const QString ttxt = r.t >= 0 ? QStringLiteral("t=%1 s").arg(r.t, 0, 'g', 6) : QStringLiteral("t=?");
    auto *it = new QListWidgetItem(
        QStringLiteral("step=%1  %2  来自 runs/%3\n%4").arg(r.step).arg(ttxt).arg(r.run_id, r.path));
    it->setData(Qt::UserRole, QVariant::fromValue(r.step));
    list->addItem(it);
  }
  list->setCurrentRow(0);
  vl->addWidget(list, 1);
  auto *bb = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
  vl->addWidget(bb);
  connect(bb, &QDialogButtonBox::accepted, &dlg, &QDialog::accept);
  connect(bb, &QDialogButtonBox::rejected, &dlg, &QDialog::reject);
  connect(list, &QListWidget::itemDoubleClicked, &dlg, &QDialog::accept);
  if (dlg.exec() != QDialog::Accepted || !list->currentItem() || !restart_step_spin_) return;
  const qint64 step = list->currentItem()->data(Qt::UserRole).toLongLong();
  restart_step_spin_->setValue(static_cast<int>(std::min<qint64>(step, 2000000000)));
  statusBar()->showMessage(QStringLiteral("已选择续算步号 step=%1").arg(step), 6000);
}

void MainWindow::refreshMonitorFromCsv() {
  QStringList chunks;
  const QString mon_path =
      current_run_dir_.isEmpty() ? QString()
                                 : QDir(current_run_dir_).filePath(QStringLiteral("monitor_timeseries.csv"));
  if (monitor_plot_ && QFileInfo::exists(mon_path)) {
    monitor_plot_->clear();
    monitor_plot_->setSeriesNames({QStringLiteral("U_max"), QStringLiteral("T_mean"), QStringLiteral("dT"),
                                   QStringLiteral("residual"), QStringLiteral("Qmax"), QStringLiteral("err_Qmax")});
    QFile f(mon_path);
    if (f.open(QIODevice::ReadOnly | QIODevice::Text)) {
      const QString header = QString::fromUtf8(f.readLine());
      const QStringList hdr = header.trimmed().split(QLatin1Char(','));
      auto colOf = [&](const QString &name) -> int { return hdr.indexOf(name); };
      const int i_t = colOf(QStringLiteral("physical_time_s"));
      const int i_wall = colOf(QStringLiteral("wall_time_s"));
      const int i_u = colOf(QStringLiteral("U_max"));
      const int i_tm = colOf(QStringLiteral("T_mean"));
      const int i_dt = colOf(QStringLiteral("dT"));
      const int i_res = colOf(QStringLiteral("residual"));
      const int i_q = colOf(QStringLiteral("Qmax"));
      const int i_eq = colOf(QStringLiteral("err_Qmax"));
      while (!f.atEnd()) {
        const QString line = QString::fromUtf8(f.readLine()).trimmed();
        if (line.isEmpty()) continue;
        const QStringList cols = line.split(QLatin1Char(','));
        bool ok_t = false;
        double t = 0;
        if (i_t >= 0 && i_t < cols.size() && !cols.at(i_t).isEmpty()) t = cols.at(i_t).toDouble(&ok_t);
        if (!ok_t && i_wall >= 0 && i_wall < cols.size()) t = cols.at(i_wall).toDouble(&ok_t);
        if (!ok_t) continue;
        auto add = [&](int col, const QString &name) {
          if (col < 0 || col >= cols.size() || cols.at(col).isEmpty()) return;
          bool ok = false;
          const double v = cols.at(col).toDouble(&ok);
          if (ok) monitor_plot_->appendPoint(name, t, v);
        };
        add(i_u, QStringLiteral("U_max"));
        add(i_tm, QStringLiteral("T_mean"));
        add(i_dt, QStringLiteral("dT"));
        add(i_res, QStringLiteral("residual"));
        add(i_q, QStringLiteral("Qmax"));
        add(i_eq, QStringLiteral("err_Qmax"));
      }
    }
    if (monitor_series_box_) monitor_plot_->setActiveSeries(monitor_series_box_->currentData().toString());
  }
  if (!monitor_text_) return;
  auto appendCsv = [&](const QString &path, const QString &title, int max_lines = 80) {
    if (!QFileInfo::exists(path)) return;
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly | QIODevice::Text)) return;
    chunks << QStringLiteral("==== %1 ====").arg(title);
    chunks << QStringLiteral("文件: %1").arg(path);
    int n = 0;
    while (!f.atEnd() && n < max_lines) {
      chunks << QString::fromUtf8(f.readLine()).trimmed();
      ++n;
    }
    if (!f.atEnd()) chunks << QStringLiteral("…(已截断，仅显示前 %1 行)").arg(max_lines);
    chunks << QString();
  };
  if (!current_run_dir_.isEmpty()) {
    appendCsv(mon_path, QStringLiteral("运行监控 (残差/U_max/T_mean)"));
    appendCsv(QDir(current_run_dir_).filePath(QStringLiteral("probes_timeseries.csv")),
              QStringLiteral("测点时序 (压力/温度等)"));
    appendCsv(QDir(current_run_dir_).filePath(QStringLiteral("probes.csv")), QStringLiteral("测点 probes.csv"));
  }
  if (chunks.isEmpty()) {
    monitor_text_->setPlainText(
        QStringLiteral("暂无监控 CSV。\n计算开始后写入 monitor_timeseries.csv；\n"
                       "residual 取自求解器 stage4.1 日志字段（诊断残差，非连续性残差）。"));
  } else {
    monitor_text_->setPlainText(chunks.join(QLatin1Char('\n')));
  }
}

void MainWindow::runSolver() {
  if (project_.casePath().isEmpty()) return;
  applyParamsToProject();
  // 仅当「计算」页主动检查过后才跳过汇总；前处理检查不算。
  // 专项验证：出厂 argv 已锁定 → 静默校验后一键开跑，不弹产品参数确认。
  if (!run_check_acked_) {
    if (isFrenchStirringValidation()) {
      showRunSettingsSummary();
      const auto confirm = QMessageBox::question(
          this, QStringLiteral("开始计算"),
          QStringLiteral("将按当前可改参数写入 argv 并启动冷坩埚搅拌 EM。确认开始？"),
          QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes);
      if (confirm != QMessageBox::Yes) return;
      QString summary;
      if (!runLocalValidation(&summary)) {
        QMessageBox::warning(this, QStringLiteral("检查未通过"), summary);
        return;
      }
      run_check_acked_ = true;
      statusBar()->showMessage(QStringLiteral("冷坩埚搅拌 EM：已同步参数，开始计算…"), 5000);
    } else if (isValidationProject()) {
      QString summary;
      if (!runLocalValidation(&summary)) {
        QMessageBox::warning(this, QStringLiteral("检查未通过"), summary);
        return;
      }
      run_check_acked_ = true;
      statusBar()->showMessage(QStringLiteral("专项算例出厂参数已锁定，开始计算…"), 5000);
    } else {
      showRunSettingsSummary();
      const auto confirm = QMessageBox::question(
          this, QStringLiteral("开始计算"),
          QStringLiteral("尚未在计算页点击「检查输入」。确认按上述设置开始计算？"),
          QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes);
      if (confirm != QMessageBox::Yes) return;
      QString summary;
      if (!runLocalValidation(&summary)) {
        QMessageBox::warning(this, QStringLiteral("检查未通过"), summary);
        return;
      }
      run_check_acked_ = true;
    }
  }
  // Product cases + French-stir validation: end_time is a free run knob (not factory-locked).
  if (!isValidationProject() || isFrenchStirringValidation()) {
    const double end_s = project_.endTimeS();
    const double out_s = project_.outputIntervalS();
    if (end_s < 1.0) {
      const auto ans = QMessageBox::warning(
          this, QStringLiteral("模拟时长过短"),
          QStringLiteral("当前模拟时长仅 %1 s，很容易「瞬间结束」且后处理几乎无帧。\n"
                         "请到「基本」页把「模拟时长」调大后再算（与正式算例相同）。\n\n仍要继续吗？")
              .arg(end_s, 0, 'g', 4),
          QMessageBox::Yes | QMessageBox::No, QMessageBox::No);
      if (ans != QMessageBox::Yes) return;
    } else if (out_s + 1e-12 >= end_s) {
      QMessageBox::information(
          this, QStringLiteral("后处理帧间隔提示"),
          QStringLiteral("后处理帧间隔（%1 s）≥ 模拟时长（%2 s），中间几乎不会写 VTP。\n"
                         "建议间隔约为时长的 1/10～1/20（例如时长 10 s → 间隔 0.5～1 s）。")
              .arg(out_s)
              .arg(end_s));
    }
  }
  const QString be = top_backend_box_ ? top_backend_box_->currentData().toString()
                                      : (run_backend_box_ ? run_backend_box_->currentData().toString()
                                                         : project_.backend());
  project_.setBackend(be);
  syncBackendBoxes(be);
  if (be == QStringLiteral("nvidia_sycl_gpu") && !ensureGpuAvailableOrWarn()) return;
  project_.save(nullptr);
  current_run_dir_ = newRunDir();
  QDir().mkpath(current_run_dir_);
  clearRunMonitors();
  timestep_console_->setPlainText(
      QStringLiteral("(启动计算… backend=%1 end=%2 s out_interval=%3 s)\n"
                     "进度在「时间步」；曲线在「监控」；原始输出在「日志」。算完请到「后处理」。")
          .arg(be)
          .arg(project_.endTimeS())
          .arg(project_.outputIntervalS()));
  if (monitor_text_) {
    monitor_text_->setPlainText(QStringLiteral("等待求解器写出监控数据…\nrun_dir=%1").arg(current_run_dir_));
  }
  awaiting_run_ = true;
  awaiting_prepare_ = false;
  setBusy(true);
  main_tabs_->setCurrentIndex(1);
  if (run_status_) run_status_->setText(QStringLiteral("(计算中…)"));
  // Prefer fingerprint dir (prepared/<fp> or prepared/latest); parent alone breaks when
  // multiple validation fingerprints exist (TEAM7 / 冷坩埚搅拌 EM).
  QString prepared = latestPreparedDir();
  if (prepared.isEmpty()) prepared = projectPreparedDir();
  solver_.run(project_.casePath(), prepared, current_run_dir_);
}

void MainWindow::stopSolver() {
  solver_.requestStop();
  QMessageBox::information(
      this, QStringLiteral("已请求停止"),
      QStringLiteral("求解器正在停止。\n"
                     "· 已写出的结果：到「后处理」→「打开结果目录」。\n"
                     "· 中断后续算：机械搅拌/专项算例请重新「开始计算」。\n"
                     "· 自然对流：若已开断点，见计算页黄色说明与日志 [ophelie][restart]。"));
}

void MainWindow::clearScene() {
  if (view_pre_) view_pre_->clearAll();
  if (view_run_) view_run_->clearAll();
  if (geom_tree_) geom_tree_->clear();
  pre_geom_user_check_.clear();
  pre_display_mode_ = 2;
  if (view_mode_) {
    view_mode_->blockSignals(true);
    view_mode_->setCurrentIndex(2);
    view_mode_->blockSignals(false);
  }
  refreshParticleInfoLabel();
  statusBar()->showMessage(QStringLiteral("已清除三维对象"), 3000);
}

void MainWindow::clearDisplayedParticles() {
  if (view_pre_) view_pre_->clearParticles();
  if (view_run_) view_run_->clearParticles();
  if (geom_tree_) {
    geom_tree_->blockSignals(true);
    QList<QTreeWidgetItem *> stale;
    for (int i = 0; i < geom_tree_->topLevelItemCount(); ++i) {
      auto *it = geom_tree_->topLevelItem(i);
      if (it && it->data(0, Qt::UserRole + 1).toString() == QStringLiteral("particles_group")) stale << it;
    }
    for (auto *it : stale) delete it;
    geom_tree_->blockSignals(false);
  }
  // 清粒子后回到「仅几何」，并同步计算页
  snapshotPreGeomTreeChecks();
  pre_display_mode_ = 0;
  if (view_mode_) {
    view_mode_->blockSignals(true);
    view_mode_->setCurrentIndex(0);
    view_mode_->blockSignals(false);
  }
  applyPreGeomTreeChecksForMode();
  refreshParticleInfoLabel();
  appendPrepLog(QStringLiteral("已清除当前粒子显示。请重新「生成粒子」后再预览；计算仍使用已保存的 prepared/Reload（若有）。"));
  statusBar()->showMessage(QStringLiteral("已清除粒子显示"), 4000);
}

void MainWindow::onMonitorSeriesChanged(int) {
  if (!monitor_plot_ || !monitor_series_box_) return;
  monitor_plot_->setActiveSeries(monitor_series_box_->currentData().toString());
}

void MainWindow::browseResultsRoot() {
  const QString start = results_root_edit_ && !results_root_edit_->text().trimmed().isEmpty()
                            ? results_root_edit_->text().trimmed()
                            : project_.projectDir();
  const QString path = QFileDialog::getExistingDirectory(this, QStringLiteral("选择计算结果存储目录"), start);
  if (path.isEmpty() || !results_root_edit_) return;
  results_root_edit_->setText(path);
  project_.setResultsRoot(path);
}

void MainWindow::importStlForSelected() {
  if (project_.casePath().isEmpty()) return;
  auto *item = geom_tree_->currentItem();
  QString role = item ? item->data(0, Qt::UserRole).toString() : QStringLiteral("crucible");
  const QString path = QFileDialog::getOpenFileName(
      this, QStringLiteral("导入几何"), QDir::homePath(),
      QStringLiteral("几何 (*.stl *.STL *.step *.STEP *.stp *.STP *.iges *.IGES *.igs *.IGS);;"
                     "STL (*.stl *.STL);;STEP (*.step *.STEP *.stp *.STP);;"
                     "IGES (*.iges *.IGES *.igs *.IGS)"));
  if (path.isEmpty()) return;

  const QString ext = QFileInfo(path).suffix().toLower();
  const bool is_cad = (ext == QStringLiteral("step") || ext == QStringLiteral("stp") ||
                       ext == QStringLiteral("iges") || ext == QStringLiteral("igs"));

  QString stl_to_import = path;
  QString err;

  if (is_cad) {
    if (project_.projectDir().isEmpty()) {
      QMessageBox::warning(this, QStringLiteral("导入失败"), QStringLiteral("请先打开或保存项目"));
      return;
    }
    const QString assets = project_.projectDir() + QStringLiteral("/assets");
    QDir().mkpath(assets);
    const QString stamp =
        QDateTime::currentDateTime().toString(QStringLiteral("yyyyMMdd_hhmmss_zzz"));
    const QString base = QFileInfo(path).completeBaseName();
    const QString job = assets + QStringLiteral("/.cad_import_") + stamp;
    QDir().mkpath(job);

    // Keep original CAD beside converted STL for regeneration / audit.
    const QString cad_dest = assets + QLatin1Char('/') + base + QLatin1Char('.') + ext;
    if (QFileInfo(cad_dest).absoluteFilePath() != QFileInfo(path).absoluteFilePath()) {
      QFile::remove(cad_dest);
      if (!QFile::copy(path, cad_dest)) {
        QMessageBox::warning(this, QStringLiteral("导入失败"),
                             QStringLiteral("无法保存原 CAD 到 assets/: %1").arg(cad_dest));
        return;
      }
    }

    const QString stl_tmp = job + QLatin1Char('/') + base + QStringLiteral(".stl");
    const QString report_tmp = job + QLatin1Char('/') + base + QStringLiteral("_import.json");

    setBusyProgress(true, QStringLiteral("正在转换 CAD → STL…"), -1);
    QString info;
    const bool ok = convertCadToStl(path, stl_tmp, report_tmp, &err, &info);
    setBusyProgress(false);

    if (!ok) {
      QDir(job).removeRecursively();
      QMessageBox::warning(this, QStringLiteral("CAD 导入失败"), err);
      return;
    }

    const QString stl_dest = assets + QLatin1Char('/') + base + QStringLiteral(".stl");
    const QString report_dest = assets + QLatin1Char('/') + base + QStringLiteral("_import.json");
    QFile::remove(stl_dest);
    QFile::remove(report_dest);
    if (!QFile::copy(stl_tmp, stl_dest)) {
      QDir(job).removeRecursively();
      QMessageBox::warning(this, QStringLiteral("导入失败"),
                           QStringLiteral("无法写入转换 STL: %1").arg(stl_dest));
      return;
    }
    QFile::copy(report_tmp, report_dest);
    QDir(job).removeRecursively();
    stl_to_import = stl_dest;
    if (!info.isEmpty()) {
      QMessageBox::information(this, QStringLiteral("CAD 已按曲面导入"), info);
      appendPrepLog(QStringLiteral("[CAD] %1").arg(info.split(QLatin1Char('\n')).value(0)));
    }
  }

  if (!project_.setRoleStl(role, stl_to_import, &err)) {
    QMessageBox::warning(this, QStringLiteral("导入失败"), err);
    return;
  }
  project_.save(nullptr);
  reloadAssemblyView();
}

void MainWindow::onGeometryItemChanged(QTreeWidgetItem *item, int) {
  if (!item) return;
  const QString name = item->data(0, Qt::UserRole).toString();
  const QString kind = item->data(0, Qt::UserRole + 1).toString();
  const bool on = item->checkState(0) == Qt::Checked;
  if (kind == QStringLiteral("particle")) {
    pre_geom_user_check_.insert(QStringLiteral("p:") + name, on);
    // 在「仅几何」模式下勾选粒子 → 切回两者
    if (on && pre_display_mode_ == 0) {
      setPreShowBoth();
      return;
    }
    const bool show = on && pre_display_mode_ != 0;
    view_pre_->setParticleVisible(name, show);
    if (view_run_) view_run_->setParticleVisible(name, show);
    refreshParticleInfoLabel();
    return;
  }
  if (kind == QStringLiteral("particles_group")) {
    for (int i = 0; i < item->childCount(); ++i) {
      auto *ch = item->child(i);
      const QString pn = ch->data(0, Qt::UserRole).toString();
      pre_geom_user_check_.insert(QStringLiteral("p:") + pn, on);
      ch->setCheckState(0, on ? Qt::Checked : Qt::Unchecked);
    }
    refreshParticleInfoLabel();
    return;
  }
  // geometry (and legacy items without kind)
  pre_geom_user_check_.insert(QStringLiteral("g:") + name, on);
  if (on && pre_display_mode_ == 1) {
    setPreShowBoth();
    return;
  }
  const bool show = on && pre_display_mode_ != 1;
  view_pre_->setGeometryVisible(name, show);
  if (view_run_) view_run_->setGeometryVisible(name, show);
}

void MainWindow::onParticleRadiusChanged(double v) {
  radius_slider_->blockSignals(true);
  radius_slider_->setValue(int(v / 0.0001));
  radius_slider_->blockSignals(false);
  view_pre_->setParticleRadius(v);
  if (view_run_) view_run_->setParticleRadius(v);
  if (view_post_) view_post_->setParticleRadius(v);
  refreshParticleInfoLabel();
}

void MainWindow::onColorFieldChanged(int index) {
  view_pre_->setColorField(field_box_->itemData(index).toString());
}

void MainWindow::onRescaleLegend() { view_pre_->rescaleLegendToData(); }

void MainWindow::onClipChanged() {
  const int i = clip_box_->currentIndex();
  view_pre_->setClipEnabled(i > 0);
  if (i > 0) {
    view_pre_->setClipAxis(i - 1);
    if (clip_frac_slider_) view_pre_->setClipOriginFraction(clip_frac_slider_->value() / 100.0);
  }
}

void MainWindow::onViewModeChanged(int index) {
  if (index == 0) setPreShowGeometryOnly();
  else if (index == 1) setPreShowParticlesOnly();
  else setPreShowBoth();
}

void MainWindow::snapshotPreGeomTreeChecks() {
  if (!geom_tree_) return;
  for (int i = 0; i < geom_tree_->topLevelItemCount(); ++i) {
    auto *it = geom_tree_->topLevelItem(i);
    if (!it) continue;
    const QString kind = it->data(0, Qt::UserRole + 1).toString();
    const QString name = it->data(0, Qt::UserRole).toString();
    if (kind == QStringLiteral("particles_group")) {
      for (int j = 0; j < it->childCount(); ++j) {
        auto *ch = it->child(j);
        if (!ch) continue;
        const QString pn = ch->data(0, Qt::UserRole).toString();
        // 仅在粒子允许显示的模式下把树勾选写回记忆，避免「仅几何」把记忆冲掉
        if (pre_display_mode_ != 0)
          pre_geom_user_check_.insert(QStringLiteral("p:") + pn, ch->checkState(0) == Qt::Checked);
      }
    } else if (kind != QStringLiteral("particle")) {
      if (pre_display_mode_ != 1)
        pre_geom_user_check_.insert(QStringLiteral("g:") + name, it->checkState(0) == Qt::Checked);
    }
  }
}

void MainWindow::applyPreGeomTreeChecksForMode() {
  if (!geom_tree_) return;
  geom_tree_->blockSignals(true);
  for (int i = 0; i < geom_tree_->topLevelItemCount(); ++i) {
    auto *it = geom_tree_->topLevelItem(i);
    if (!it) continue;
    const QString kind = it->data(0, Qt::UserRole + 1).toString();
    const QString name = it->data(0, Qt::UserRole).toString();
    if (kind == QStringLiteral("particles_group")) {
      int checked_n = 0;
      for (int j = 0; j < it->childCount(); ++j) {
        auto *ch = it->child(j);
        if (!ch) continue;
        const QString pn = ch->data(0, Qt::UserRole).toString();
        const bool want = pre_geom_user_check_.value(QStringLiteral("p:") + pn, true);
        const bool show_check = (pre_display_mode_ != 0) && want;
        ch->setCheckState(0, show_check ? Qt::Checked : Qt::Unchecked);
        if (show_check) ++checked_n;
      }
      it->setCheckState(0, checked_n > 0 ? Qt::Checked : Qt::Unchecked);
    } else if (kind != QStringLiteral("particle")) {
      const bool want = pre_geom_user_check_.value(QStringLiteral("g:") + name, true);
      const bool show_check = (pre_display_mode_ != 1) && want;
      it->setCheckState(0, show_check ? Qt::Checked : Qt::Unchecked);
    }
  }
  geom_tree_->blockSignals(false);
  syncGeomTreeVisibilityToView();
}

void MainWindow::setPreShowGeometryOnly() {
  snapshotPreGeomTreeChecks();
  pre_display_mode_ = 0;
  if (view_mode_) {
    view_mode_->blockSignals(true);
    view_mode_->setCurrentIndex(0);
    view_mode_->blockSignals(false);
  }
  applyPreGeomTreeChecksForMode();
  refreshParticleInfoLabel();
}

void MainWindow::setPreShowParticlesOnly() {
  snapshotPreGeomTreeChecks();
  pre_display_mode_ = 1;
  if (view_mode_) {
    view_mode_->blockSignals(true);
    view_mode_->setCurrentIndex(1);
    view_mode_->blockSignals(false);
  }
  if (view_pre_ && view_pre_->particleCount() == 0) showPreparedParticles();
  applyPreGeomTreeChecksForMode();
  refreshParticleInfoLabel();
}

void MainWindow::setPreShowBoth() {
  snapshotPreGeomTreeChecks();
  pre_display_mode_ = 2;
  if (view_mode_) {
    view_mode_->blockSignals(true);
    view_mode_->setCurrentIndex(2);
    view_mode_->blockSignals(false);
  }
  applyPreGeomTreeChecksForMode();
  refreshParticleInfoLabel();
}

void MainWindow::syncGeomTreeVisibilityToView() {
  if (!geom_tree_ || !view_pre_) return;
  for (int i = 0; i < geom_tree_->topLevelItemCount(); ++i) {
    auto *it = geom_tree_->topLevelItem(i);
    if (!it) continue;
    const QString kind = it->data(0, Qt::UserRole + 1).toString();
    const QString name = it->data(0, Qt::UserRole).toString();
    if (kind == QStringLiteral("particle")) {
      const bool want = pre_geom_user_check_.value(QStringLiteral("p:") + name, it->checkState(0) == Qt::Checked);
      const bool show = want && pre_display_mode_ != 0;
      view_pre_->setParticleVisible(name, show);
      if (view_run_) view_run_->setParticleVisible(name, show);
    } else if (kind == QStringLiteral("particles_group")) {
      for (int j = 0; j < it->childCount(); ++j) {
        auto *ch = it->child(j);
        const QString pn = ch->data(0, Qt::UserRole).toString();
        const bool want = pre_geom_user_check_.value(QStringLiteral("p:") + pn, ch->checkState(0) == Qt::Checked);
        const bool show = want && pre_display_mode_ != 0;
        view_pre_->setParticleVisible(pn, show);
        if (view_run_) view_run_->setParticleVisible(pn, show);
      }
    } else {
      const bool want = pre_geom_user_check_.value(QStringLiteral("g:") + name, it->checkState(0) == Qt::Checked);
      const bool show = want && pre_display_mode_ != 1;
      view_pre_->setGeometryVisible(name, show);
      if (view_run_) view_run_->setGeometryVisible(name, show);
    }
  }
  // 仅粒子：确保计算页里没有残留几何（树项之外的角色名也关掉）
  if (view_run_ && pre_display_mode_ == 1) {
    for (const auto &gn : view_run_->geometryNames()) view_run_->setGeometryVisible(gn, false);
  }
  if (view_run_ && pre_display_mode_ == 0) {
    for (const auto &pn : view_run_->particleNames()) view_run_->setParticleVisible(pn, false);
  }
}

void MainWindow::setPostShowGeometryOnly() {
  post_display_mode_ = 0;
  if (!view_post_) return;
  view_post_->setAllParticlesVisible(false);
  if (post_geom_tree_) {
    for (int i = 0; i < post_geom_tree_->topLevelItemCount(); ++i) {
      auto *it = post_geom_tree_->topLevelItem(i);
      if (!it) continue;
      const QString key = it->data(0, Qt::UserRole).toString();
      if (key.startsWith(QStringLiteral("__post_particles"))) continue;
      const bool on = it->checkState(0) == Qt::Checked;
      post_visibility_[key] = on;
      view_post_->setGeometryVisible(key, on);
    }
  }
}

void MainWindow::setPostShowParticlesOnly() {
  post_display_mode_ = 1;
  if (!view_post_) return;
  view_post_->setAllGeometryVisible(false);
  for (const auto &pn : view_post_->particleNames()) {
    const QString key = QStringLiteral("__post_particles__/%1").arg(pn);
    const bool on = post_visibility_.value(key, post_visibility_.value(QStringLiteral("__post_particles__"), true));
    view_post_->setParticleVisible(pn, on);
  }
}

void MainWindow::setPostShowBoth() {
  post_display_mode_ = 2;
  syncPostTreeVisibilityToView();
}

void MainWindow::syncPostTreeVisibilityToView() {
  if (!view_post_ || !post_geom_tree_) return;
  for (int i = 0; i < post_geom_tree_->topLevelItemCount(); ++i) {
    auto *it = post_geom_tree_->topLevelItem(i);
    if (!it) continue;
    const QString key = it->data(0, Qt::UserRole).toString();
    const bool checked = it->checkState(0) == Qt::Checked;
    post_visibility_[key] = checked;
    if (key.startsWith(QStringLiteral("__post_particles__/"))) {
      const QString ser = key.mid(QStringLiteral("__post_particles__/").size());
      view_post_->setParticleVisible(ser, (post_display_mode_ != 0) && checked);
    } else if (key == QStringLiteral("__post_particles__")) {
      for (const auto &pn : view_post_->particleNames())
        view_post_->setParticleVisible(pn, (post_display_mode_ != 0) && checked);
    } else {
      view_post_->setGeometryVisible(key, (post_display_mode_ != 1) && checked);
    }
  }
}

void MainWindow::onFieldsChanged(const QStringList &fields) {
  const QString cur = field_box_->currentData().toString();
  field_box_->blockSignals(true);
  field_box_->clear();
  field_box_->addItem(QStringLiteral("纯色 (不上色)"), QString());
  for (const auto &f : fields) field_box_->addItem(f, f);
  const int idx = field_box_->findData(cur);
  field_box_->setCurrentIndex(idx >= 0 ? idx : 0);
  field_box_->blockSignals(false);
}

QString MainWindow::projectPreparedDir() const {
  return QDir(project_.projectDir()).filePath(QStringLiteral("prepared"));
}

QString MainWindow::newRunDir() const {
  const QString id = QDateTime::currentDateTimeUtc().toString(QStringLiteral("yyyyMMdd_HHmmss"));
  const QString root = project_.resultsRoot().trimmed().isEmpty()
                           ? QDir(project_.projectDir()).filePath(QStringLiteral("runs"))
                           : project_.resultsRoot().trimmed();
  return QDir(root).filePath(id);
}

QString MainWindow::latestPreparedReloadDir() const {
  const QString prep = projectPreparedDir();
  const QString latest = QDir(prep).filePath(QStringLiteral("latest"));
  if (QFileInfo::exists(latest)) {
    QFile f(latest);
    if (f.open(QIODevice::ReadOnly)) {
      const QString fp = QString::fromUtf8(f.readAll()).trimmed();
      const QString cand = QDir(prep).filePath(fp + QStringLiteral("/reload"));
      if (QDir(cand).exists()) return cand;
    }
  }
  // single fingerprint
  const auto dirs = QDir(prep).entryList(QDir::Dirs | QDir::NoDotAndDotDot);
  for (const auto &d : dirs) {
    const QString cand = QDir(prep).filePath(d + QStringLiteral("/reload"));
    if (QDir(cand).exists()) return cand;
  }
  return {};
}

void MainWindow::setBusy(bool busy) {
  main_tabs_->setEnabled(true);
  for (auto *w : std::initializer_list<QWidget *>{
           melt_mm_, t0_spin_, heat_mode_, cooling_mode_, h_side_spin_, h_bottom_spin_, h_free_spin_,
           emissivity_spin_, t_cool_spin_, power_kw_, dp_mm_, end_spin_, out_int_spin_, backend_box_, sigma_spin_,
           mu_spin_, rho_spin_, cp_spin_, k_spin_, beta_spin_, buoyancy_model_box_, freq_spin_, current_spin_,
           id_mm_, relax_spin_, vtp_every_spin_, hydro_spin_, hydro_u_quiet_spin_, hydro_quiet_steps_spin_,
           hydro_min_time_spin_, case_box_, validation_box_, top_backend_box_}) {
    if (w) w->setEnabled(!busy);
  }
  if (!busy) {
    applyCoolingBoundaryPreset(false);
    applyHeatingModeUi();
    applyPaddleModeUi();
    if (buoyancy_model_box_) {
      const bool nc = !(case_allows_stir_toggle_ && stir_box_ && stir_box_->isChecked());
      buoyancy_model_box_->setEnabled(nc);
    }
  }
  stir_box_->setEnabled(!busy && case_allows_stir_toggle_);
  const bool french_stir = isFrenchStirringValidation();
  const bool stir_on = (case_allows_stir_toggle_ && stir_box_ && stir_box_->isChecked()) || french_stir;
  if (paddle_mode_box_) paddle_mode_box_->setEnabled(!busy && stir_on && !french_stir);
  if (paddle_constitutive_box_) {
    const bool elastic =
        stir_on && !french_stir && paddle_mode_box_ &&
        paddle_mode_box_->currentData().toString() == QStringLiteral("elastic_driven");
    paddle_constitutive_box_->setEnabled(!busy && elastic);
  }
  if (paddle_young_spin_) {
    const bool elastic =
        stir_on && !french_stir && paddle_mode_box_ &&
        paddle_mode_box_->currentData().toString() == QStringLiteral("elastic_driven");
    paddle_young_spin_->setEnabled(!busy && elastic);
  }
  rpm_spin_->setEnabled(!busy && stir_on);
  paddle_h_mm_->setEnabled(!busy && stir_on && !french_stir);
  ramp_spin_->setEnabled(!busy && stir_on && !french_stir);
  if (display_dp_coil_mm_) display_dp_coil_mm_->setEnabled(!busy);
  if (display_dp_cooling_mm_) display_dp_cooling_mm_->setEnabled(!busy);
  if (!busy && french_stir) {
    if (param_tabs_) param_tabs_->setEnabled(true);
    if (case_box_) case_box_->setEnabled(false);
    if (end_spin_) end_spin_->setEnabled(true);
    if (out_int_spin_) out_int_spin_->setEnabled(true);
    if (dp_mm_) dp_mm_->setEnabled(true);
    if (rpm_spin_) rpm_spin_->setEnabled(true);
    if (power_kw_) power_kw_->setEnabled(true);
    if (freq_spin_) freq_spin_->setEnabled(true);
    applyHeatingModeUi();
    applyCoolingBoundaryPreset(false);
  } else if (!busy && validationPhysicsLocked()) {
    setValidationParamsLocked(true);
  }
  run_status_->setText(busy ? QStringLiteral("(忙碌)") : QStringLiteral("(空闲)"));
}

void MainWindow::onStageChanged(SolverProcess::Stage stage) {
  static const char *names[] = {"idle", "validating", "preparing", "running", "stopping",
                                "completed", "cancelled", "failed"};
  const int i = static_cast<int>(stage);
  status_stage_->setText(QStringLiteral("状态: %1").arg(QString::fromUtf8(names[i])));
}

void MainWindow::appendTimestepRow(const QJsonObject &o) {
  const int row = timestep_table_->rowCount();
  timestep_table_->insertRow(row);
  auto set = [&](int col, const QString &s) { timestep_table_->setItem(row, col, new QTableWidgetItem(s)); };
  QString phase = o.value(QStringLiteral("phase_label")).toString();
  if (phase.isEmpty()) {
    const QString p = o.value(QStringLiteral("phase")).toString(o.value(QStringLiteral("stage")).toString());
    if (p == QStringLiteral("em")) phase = QStringLiteral("电磁");
    else if (p == QStringLiteral("settle")) phase = QStringLiteral("沉降");
    else if (p == QStringLiteral("flow")) phase = QStringLiteral("流体");
    else if (p == QStringLiteral("init") || p == QStringLiteral("run")) phase = QStringLiteral("启动");
    else phase = p.isEmpty() ? QStringLiteral("—") : p;
  }
  set(0, QString::number(row + 1));
  set(1, phase);
  set(2, o.contains(QStringLiteral("physical_time_s"))
             ? QString::number(o.value(QStringLiteral("physical_time_s")).toDouble(), 'g', 4)
             : QStringLiteral("—"));
  set(3, o.contains(QStringLiteral("step")) ? QString::number(o.value(QStringLiteral("step")).toInt())
                                            : QStringLiteral("—"));
  set(4, o.contains(QStringLiteral("U_max")) ? QString::number(o.value(QStringLiteral("U_max")).toDouble(), 'g', 4)
                                             : QStringLiteral("—"));
  set(5, o.contains(QStringLiteral("T_mean")) ? QString::number(o.value(QStringLiteral("T_mean")).toDouble(), 'g', 4)
                                              : QStringLiteral("—"));
  set(6, o.contains(QStringLiteral("dT")) ? QString::number(o.value(QStringLiteral("dT")).toDouble(), 'g', 4)
                                          : QStringLiteral("—"));
  set(7, o.contains(QStringLiteral("residual"))
             ? QString::number(o.value(QStringLiteral("residual")).toDouble(), 'g', 4)
             : QStringLiteral("—"));
  set(8, o.contains(QStringLiteral("wall_time_s"))
             ? QString::number(o.value(QStringLiteral("wall_time_s")).toDouble(), 'g', 4)
             : QStringLiteral("—"));
  timestep_table_->scrollToBottom();
  if (timestep_console_) {
    auto *bar = timestep_console_->verticalScrollBar();
    if (bar) bar->setValue(bar->maximum());
  }
}

void MainWindow::onEventLine(const QString &line) {
  onLogLine(QStringLiteral("[event] %1").arg(line));
  const auto doc = QJsonDocument::fromJson(line.toUtf8());
  if (!doc.isObject()) {
    // non-JSON stdout from relax binary while preparing
    if (solver_.stage() == SolverProcess::Stage::Preparing) appendPrepLog(line);
    return;
  }
  const auto o = doc.object();
  const QString ev = o.value(QStringLiteral("event")).toString();
  const QString stage = o.value(QStringLiteral("stage")).toString();
  if (stage == QStringLiteral("prepare") || solver_.stage() == SolverProcess::Stage::Preparing) {
    appendPrepLog(line);
  }
  if (ev == QStringLiteral("start") && stage == QStringLiteral("run")) {
    if (timestep_console_) {
      timestep_console_->appendPlainText(
          QStringLiteral("[start] backend=%1 selector=%2")
              .arg(o.value(QStringLiteral("backend")).toString())
              .arg(o.value(QStringLiteral("device_selector")).toString()));
    }
    if (run_status_) run_status_->setText(QStringLiteral("(求解器已启动)"));
  }
  if (ev == QStringLiteral("progress") || ev == QStringLiteral("timestep")) {
    if (stage != QStringLiteral("prepare")) {
      const QString phase = o.value(QStringLiteral("phase")).toString(
          stage == QStringLiteral("em") || stage == QStringLiteral("settle") || stage == QStringLiteral("flow")
              ? stage
              : QStringLiteral("flow"));
      QString phase_label = o.value(QStringLiteral("phase_label")).toString();
      if (phase_label.isEmpty()) {
        if (phase == QStringLiteral("em")) phase_label = QStringLiteral("电磁");
        else if (phase == QStringLiteral("settle")) phase_label = QStringLiteral("沉降");
        else if (phase == QStringLiteral("flow")) phase_label = QStringLiteral("流体");
        else if (phase == QStringLiteral("init")) phase_label = QStringLiteral("启动");
        else phase_label = QStringLiteral("运行");
      }
      const QString tag = QStringLiteral("[%1]").arg(phase_label);

      if (phase == QStringLiteral("em")) {
        if (o.contains(QStringLiteral("step")))
          live_n_->setText(QStringLiteral("迭代: %1").arg(o.value(QStringLiteral("step")).toInt()));
        live_t_->setText(QStringLiteral("阶段: 电磁"));
      } else if (phase == QStringLiteral("settle")) {
        live_t_->setText(QStringLiteral("阶段: 沉降"));
        if (o.contains(QStringLiteral("physical_time_s")))
          live_t_->setText(QStringLiteral("沉降 t: %1").arg(o.value(QStringLiteral("physical_time_s")).toDouble(), 0, 'g', 4));
        if (o.contains(QStringLiteral("step")))
          live_n_->setText(QStringLiteral("N: %1").arg(o.value(QStringLiteral("step")).toInt()));
      } else {
        if (o.contains(QStringLiteral("physical_time_s")))
          live_t_->setText(QStringLiteral("t: %1").arg(o.value(QStringLiteral("physical_time_s")).toDouble(), 0, 'g', 4));
        if (o.contains(QStringLiteral("step")))
          live_n_->setText(QStringLiteral("N: %1").arg(o.value(QStringLiteral("step")).toInt()));
      }
      if (o.contains(QStringLiteral("dt_s")))
        live_dt_->setText(QStringLiteral("dt: %1").arg(o.value(QStringLiteral("dt_s")).toDouble(), 0, 'g', 4));
      if (o.contains(QStringLiteral("U_max")))
        live_umax_->setText(QStringLiteral("U_max: %1").arg(o.value(QStringLiteral("U_max")).toDouble(), 0, 'g', 4));
      if (o.contains(QStringLiteral("wall_time_s")))
        live_wall_->setText(QStringLiteral("wall: %1").arg(o.value(QStringLiteral("wall_time_s")).toDouble(), 0, 'g', 4));
      if (live_res_ && o.contains(QStringLiteral("residual")))
        live_res_->setText(QStringLiteral("res: %1").arg(o.value(QStringLiteral("residual")).toDouble(), 0, 'g', 4));
      const QString msg_raw = o.value(QStringLiteral("message")).toString();
      QString milestone = o.value(QStringLiteral("milestone")).toString();
      // 兼容旧事件：仅有 EM freeze / settle done 原文时也弹出阶段提示
      if (milestone.isEmpty()) {
        if (msg_raw.contains(QStringLiteral("EM freeze:")))
          milestone = QStringLiteral("em_done");
        else if (msg_raw.contains(QStringLiteral("hydro settle done:")))
          milestone = QStringLiteral("settle_done");
        else if (msg_raw.contains(QStringLiteral("[stage4.1] hydro:")) &&
                 !msg_raw.contains(QStringLiteral("hydro settle")))
          milestone = QStringLiteral("settle_start");
      }
      if (milestone == QStringLiteral("em_done")) {
        if (run_status_) run_status_->setText(QStringLiteral("(电磁完成 → 静水沉降…)"));
        statusBar()->showMessage(QStringLiteral("电磁计算完成，开始静水沉降"), 10000);
        if (timestep_console_)
          timestep_console_->appendPlainText(
              QStringLiteral("======== 电磁完成 → 进入静水沉降 ========"));
      } else if (milestone == QStringLiteral("settle_start")) {
        if (run_status_) run_status_->setText(QStringLiteral("(静水沉降中…)"));
        statusBar()->showMessage(QStringLiteral("静水沉降进行中（完成前可能较久无新日志）"), 8000);
      } else if (milestone == QStringLiteral("settle_diverged")) {
        const QString reason = o.value(QStringLiteral("settle_exit_reason")).toString(QStringLiteral("dt_ac_collapse"));
        if (run_status_) run_status_->setText(QStringLiteral("(沉降发散，已中止)"));
        statusBar()->showMessage(
            QStringLiteral("静水沉降发散（%1）：可加长沉降后重试").arg(reason), 15000);
        if (timestep_console_)
          timestep_console_->appendPlainText(
              QStringLiteral("======== 沉降发散 reason=%1 → 已中止计算 ========").arg(reason));
      } else if (milestone == QStringLiteral("flow_aborted")) {
        if (run_status_) run_status_->setText(QStringLiteral("(流体数值中止)"));
        statusBar()->showMessage(QStringLiteral("流体 Doc224 数值中止（非卡死）"), 15000);
        if (timestep_console_)
          timestep_console_->appendPlainText(
              QStringLiteral("======== 流体 Doc224 数值中止 → 计算结束 ========"));
      } else if (milestone == QStringLiteral("settle_done")) {
        QString reason = o.value(QStringLiteral("settle_exit_reason")).toString();
        if (reason.isEmpty()) {
          const QRegularExpression re(QStringLiteral("reason=([A-Za-z0-9_]+)"));
          const auto m = re.match(msg_raw);
          reason = m.hasMatch() ? m.captured(1) : QStringLiteral("max_time");
        }
        if (run_status_)
          run_status_->setText(QStringLiteral("(沉降完成 reason=%1 → 流体…)").arg(reason));
        statusBar()->showMessage(QStringLiteral("静水沉降完成（reason=%1），开始流体计算").arg(reason), 8000);
        if (timestep_console_)
          timestep_console_->appendPlainText(
              QStringLiteral("======== 沉降完成 reason=%1 → 进入流体计算 ========").arg(reason));
      }

      if (timestep_console_) {
        const QString body = msg_raw.isEmpty() ? line : msg_raw;
        timestep_console_->appendPlainText(body.startsWith(QLatin1Char('[')) ? body : (tag + QLatin1Char(' ') + body));
      }
      // 有步进/时间/残差的结构化进度写入表格（含电磁 phi_pcg 迭代、沉降心跳）
      if (o.contains(QStringLiteral("step")) || o.contains(QStringLiteral("physical_time_s")) ||
          (phase == QStringLiteral("em") && o.contains(QStringLiteral("residual"))) ||
          !milestone.isEmpty())
        appendTimestepRow(o);
      // live monitor snippet from event fields（流体物理时间轴；电磁用 wall 作横轴）
      if (monitor_plot_) {
        const double t = o.contains(QStringLiteral("physical_time_s"))
                             ? o.value(QStringLiteral("physical_time_s")).toDouble()
                             : o.value(QStringLiteral("wall_time_s")).toDouble();
        auto add = [&](const char *key) {
          if (o.contains(QString::fromUtf8(key)))
            monitor_plot_->appendPoint(QString::fromUtf8(key), t, o.value(QString::fromUtf8(key)).toDouble());
        };
        add("U_max");
        add("T_mean");
        add("dT");
        add("residual");
        add("Qmax");
        add("err_Qmax");
      }
      if (monitor_text_ && (o.contains(QStringLiteral("residual")) || o.contains(QStringLiteral("T_mean")) ||
                            o.contains(QStringLiteral("U_max")) || o.contains(QStringLiteral("Qmax")) ||
                            o.contains(QStringLiteral("err_Qmax")))) {
        monitor_text_->appendPlainText(
            QStringLiteral("%1 t=%2 N=%3 U_max=%4 T_mean=%5 dT=%6 residual=%7")
                .arg(tag)
                .arg(o.contains(QStringLiteral("physical_time_s"))
                         ? QString::number(o.value(QStringLiteral("physical_time_s")).toDouble(), 'g', 4)
                         : QStringLiteral("-"))
                .arg(o.contains(QStringLiteral("step")) ? QString::number(o.value(QStringLiteral("step")).toInt())
                                                        : QStringLiteral("-"))
                .arg(o.contains(QStringLiteral("U_max")) ? QString::number(o.value(QStringLiteral("U_max")).toDouble(), 'g', 4)
                                                         : QStringLiteral("-"))
                .arg(o.contains(QStringLiteral("T_mean"))
                         ? QString::number(o.value(QStringLiteral("T_mean")).toDouble(), 'g', 4)
                         : QStringLiteral("-"))
                .arg(o.contains(QStringLiteral("dT")) ? QString::number(o.value(QStringLiteral("dT")).toDouble(), 'g', 4)
                                                      : QStringLiteral("-"))
                .arg(o.contains(QStringLiteral("residual"))
                         ? QString::number(o.value(QStringLiteral("residual")).toDouble(), 'g', 4)
                         : QStringLiteral("-")));
      }
      if (run_status_ && milestone.isEmpty()) {
        if (phase == QStringLiteral("em"))
          run_status_->setText(QStringLiteral("(电磁计算中…)"));
        else if (phase == QStringLiteral("settle"))
          run_status_->setText(QStringLiteral("(静水沉降中…)"));
        else if (phase == QStringLiteral("flow"))
          run_status_->setText(QStringLiteral("(流体计算中…)"));
        else
          run_status_->setText(QStringLiteral("(计算中…)"));
      }
    } else {
      const int step = o.value(QStringLiteral("step")).toInt();
      const int total = o.value(QStringLiteral("total")).toInt();
      if (total > 0) {
        appendPrepLog(QStringLiteral("伪时间步 %1 / %2  (%3)")
                          .arg(step)
                          .arg(total)
                          .arg(o.value(QStringLiteral("message")).toString()));
      } else if (!o.value(QStringLiteral("message")).toString().isEmpty()) {
        appendPrepLog(o.value(QStringLiteral("message")).toString());
      }
    }
  }
  if (ev == QStringLiteral("error")) {
    const QString msg = o.value(QStringLiteral("message")).toString();
    statusBar()->showMessage(msg, 12000);
    appendPrepLog(QStringLiteral("错误: %1").arg(msg));
    if (log_text_) log_text_->appendPlainText(QStringLiteral("[error] %1").arg(msg));
    if (timestep_console_ && !msg.isEmpty()) timestep_console_->appendPlainText(msg);
    {
      const QString ms = o.value(QStringLiteral("milestone")).toString();
      if (ms == QStringLiteral("settle_diverged") && run_status_)
        run_status_->setText(QStringLiteral("(沉降发散，已中止)"));
      if (ms == QStringLiteral("flow_aborted") && run_status_)
        run_status_->setText(QStringLiteral("(流体数值中止)"));
    }
    if (awaiting_run_ || stage == QStringLiteral("backend") || stage == QStringLiteral("run") ||
        stage == QStringLiteral("settle") || stage == QStringLiteral("flow")) {
      QMessageBox::warning(this, QStringLiteral("计算错误"), msg);
    }
  }
  if (ev == QStringLiteral("end") && stage == QStringLiteral("prepare")) {
    appendPrepLog(QStringLiteral("预处理完成，正在加载粒子预览…"));
    showPreparedParticles();
  }
  if (ev == QStringLiteral("end") && stage == QStringLiteral("run")) {
    current_run_dir_ = o.value(QStringLiteral("run_dir")).toString(current_run_dir_);
    refreshMonitorFromCsv();
    refreshPostFrames();
    if (run_status_) {
      run_status_->setText(QStringLiteral("(%1)").arg(o.value(QStringLiteral("status")).toString(QStringLiteral("结束"))));
    }
  }
}

void MainWindow::onLogLine(const QString &line) {
  if (log_text_) log_text_->appendPlainText(line);
  if (solver_.stage() == SolverProcess::Stage::Preparing) appendPrepLog(line);
}

void MainWindow::onSolverFinished(int code, SolverProcess::Stage stage) {
  setBusy(false);
  setBusyProgress(false);
  onLogLine(QStringLiteral("求解器结束 exit=%1 stage=%2").arg(code).arg(static_cast<int>(stage)));
  const bool was_prepare = awaiting_prepare_;
  const bool was_run = awaiting_run_;
  if (awaiting_prepare_) {
    awaiting_prepare_ = false;
    if (code == 0) {
      appendPrepLog(QStringLiteral("生成粒子成功，加载预览"));
      showPreparedParticles();
      QMessageBox::information(this, QStringLiteral("生成粒子完成"),
                               QStringLiteral("粒子生成已正常结束。可在左侧勾选查看各粒子层。"));
    } else {
      appendPrepLog(QStringLiteral("生成粒子失败 exit=%1").arg(code));
      QMessageBox::critical(this, QStringLiteral("生成粒子异常退出"),
                            QStringLiteral("生成粒子未正常结束（exit=%1）。\n请查看前处理进度/日志。").arg(code));
    }
  }
  if (awaiting_run_) {
    awaiting_run_ = false;
    if (code == 0) {
      const bool team7 = isTeam7Validation();
      // TEAM7：甲方只要 Bz 对比表，不算后不加载粒子云图。
      if (!team7) {
        refreshPostFrames();
        // Validation / 2D cases often have no STL — force particle view and last frame.
        if (isValidationProject()) setPostShowParticlesOnly();
        if (frame_box_ && frame_box_->count() > 0) {
          frame_box_->blockSignals(true);
          frame_box_->setCurrentIndex(frame_box_->count() - 1);
          frame_box_->blockSignals(false);
          if (frame_slider_) {
            frame_slider_->blockSignals(true);
            frame_slider_->setValue(frame_box_->count() - 1);
            frame_slider_->blockSignals(false);
          }
          loadCurrentPostFrame();
        }
        if (main_tabs_) main_tabs_->setCurrentIndex(2);  // 后处理
      } else if (main_tabs_) {
        main_tabs_->setCurrentIndex(1);  // 计算页看验收摘要
      }
      // FZG (and any run with pinion curves): open 曲线 tab so 甲方立刻看到剖面对比
      const bool has_pinion_curve =
          !current_run_dir_.isEmpty() &&
          (QFileInfo::exists(QDir(current_run_dir_).filePath(QStringLiteral("pinion_vs_literature_curves.csv"))) ||
           QFileInfo::exists(
               QDir(current_run_dir_).filePath(QStringLiteral("metrics/pinion_vs_literature_curves.csv"))));
      if (!team7 && has_pinion_curve && post_view_tabs_) post_view_tabs_->setCurrentIndex(1);
      if (run_status_) run_status_->setText(QStringLiteral("(已完成)"));
      QString extra;
      const int nframes = team7 ? 0 : post_steps_.size();
      const QString probe_text = formatProbeTemperatureSummary(current_run_dir_);
      if (!team7 && !probe_text.isEmpty() && post_view_tabs_) post_view_tabs_->setCurrentIndex(1);  // 曲线
      if (!current_run_dir_.isEmpty()) {
        showValidationReportSummary(current_run_dir_);
        const QString vr = QDir(current_run_dir_).filePath(QStringLiteral("validation_report.json"));
        if (QFileInfo::exists(vr)) {
          QFile f(vr);
          if (f.open(QIODevice::ReadOnly)) {
            const auto o = QJsonDocument::fromJson(f.readAll()).object();
            const QString qty = o.value(QStringLiteral("compare_quantity")).toString();
            const QString refv = o.value(QStringLiteral("reference_value")).toString(
                o.value(QStringLiteral("reference_note")).toString());
            const QString meas = o.value(QStringLiteral("measured")).toString();
            const QString err = o.value(QStringLiteral("error")).toString();
            const QString tol = o.value(QStringLiteral("tol")).toString(
                o.value(QStringLiteral("gate_tol")).toVariant().toString());
            const QString head = o.value(QStringLiteral("headline")).toString();
            const int passed = o.value(QStringLiteral("passed")).toInt();
            const auto details = o.value(QStringLiteral("details")).toObject();
            QStringList bits;
            if (!qty.isEmpty()) bits << QStringLiteral("对比量: %1").arg(qty);
            if (!refv.isEmpty()) bits << QStringLiteral("目标/参考: %1").arg(refv);
            if (!meas.isEmpty()) bits << QStringLiteral("计算值: %1").arg(meas);
            if (!err.isEmpty()) bits << QStringLiteral("误差: %1").arg(err);
            if (!tol.isEmpty()) bits << QStringLiteral("门槛: %1").arg(tol);
            bits << QStringLiteral("passed=%1").arg(passed);
            if (details.value(QStringLiteral("display_source")).toString() == QStringLiteral("frozen_baseline")) {
              bits << QStringLiteral("展示: 冻结基线曲线（现场 L2=%1% 已超门槛，另存 metrics/live_*）")
                           .arg(details.value(QStringLiteral("live_relative_L2_pct")).toVariant().toString());
            }
            if (!head.isEmpty()) bits << head;
            extra = QStringLiteral("\n\n%1\n详见 validation_report.json / metrics/").arg(bits.join(QLatin1Char('\n')));
          }
        }
      }
      if (!probe_text.isEmpty()) {
        extra = QStringLiteral("\n\n%1%2").arg(probe_text, extra);
        if (monitor_text_) {
          const QString prev = monitor_text_->toPlainText().trimmed();
          monitor_text_->setPlainText(prev.isEmpty() ? probe_text
                                                     : QStringLiteral("%1\n\n%2").arg(probe_text, prev));
        }
      }
      QString frame_hint;
      if (team7) {
        frame_hint = QStringLiteral("TEAM7 不展示粒子云图；请看计算页验收摘要与 metrics/A2_B2_phase0_table.csv。");
      } else {
        frame_hint = QStringLiteral("后处理时间步数: %1").arg(nframes);
        if (has_pinion_curve) {
          frame_hint += QStringLiteral("\n已切到「后处理 → 曲线」：文献小轮 / 计算小轮 V/Vt。");
        } else if (!probe_text.isEmpty()) {
          frame_hint += QStringLiteral("\n已切到「后处理 → 曲线」；上方对话框列出测点末时刻温度。");
        } else if (nframes == 0) {
          frame_hint += QStringLiteral("\n（无粒子帧：点「刷新帧列表」或「打开结果目录」；若仍无 VTP 见 validation_report frames_note）");
        } else {
          frame_hint += QStringLiteral("\n已自动切到「后处理」并加载末帧；着色选 Temperature / Velocity。");
        }
      }
      QMessageBox::information(
          this, QStringLiteral("计算完成"),
          QStringLiteral("计算已正常结束。\n结果目录:\n%1\n%2%3")
              .arg(current_run_dir_.isEmpty() ? QStringLiteral("(未知)") : current_run_dir_)
              .arg(frame_hint)
              .arg(extra));
    } else if (stage == SolverProcess::Stage::Cancelled) {
      if (run_status_) run_status_->setText(QStringLiteral("(已停止)"));
      refreshPostFrames();
      QMessageBox::warning(
          this, QStringLiteral("计算已停止"),
          QStringLiteral("计算被用户停止。\nrun_dir=%1\n"
                         "若已有 VTP：打开「后处理」。\n"
                         "续算：机械搅拌/专项算例请重新开始；自然对流见计算页黄色断点说明。")
              .arg(current_run_dir_));
    } else {
      // Validation menus return exit=2 when literature gate fails even if the solver finished OK
      // (e.g. FZG PIV L2>10%). Treat that as "验收未过", still open 后处理 — not a crash.
      int report_solver_rc = -1;
      int report_passed = -1;
      QString gate_extra;
      auto read_gate = [&](const QString &path) {
        QFile f(path);
        if (!f.open(QIODevice::ReadOnly)) return;
        const auto o = QJsonDocument::fromJson(f.readAll()).object();
        if (o.contains(QStringLiteral("return_code")))
          report_solver_rc = o.value(QStringLiteral("return_code")).toInt();
        if (o.contains(QStringLiteral("passed"))) report_passed = o.value(QStringLiteral("passed")).toInt();
        QStringList bits;
        const QString qty = o.value(QStringLiteral("compare_quantity")).toString();
        const QString refv = o.value(QStringLiteral("reference_value")).toString(
            o.value(QStringLiteral("reference_note")).toString());
        const QString meas = o.value(QStringLiteral("measured")).toString();
        const QString head = o.value(QStringLiteral("headline")).toString();
        if (!qty.isEmpty()) bits << QStringLiteral("对比量: %1").arg(qty);
        if (!refv.isEmpty()) bits << QStringLiteral("目标/参考: %1").arg(refv);
        if (!meas.isEmpty()) bits << QStringLiteral("计算值: %1").arg(meas);
        if (!head.isEmpty()) bits << head;
        if (!bits.isEmpty()) gate_extra = QStringLiteral("\n\n%1").arg(bits.join(QLatin1Char('\n')));
      };
      if (!current_run_dir_.isEmpty()) {
        const QString vr = QDir(current_run_dir_).filePath(QStringLiteral("validation_report.json"));
        const QString sm = QDir(current_run_dir_).filePath(QStringLiteral("summary.json"));
        if (QFileInfo::exists(vr))
          read_gate(vr);
        else if (QFileInfo::exists(sm))
          read_gate(sm);
      }
      const bool gate_fail_only = (report_solver_rc == 0 && report_passed == 0);
      const bool team7 = isTeam7Validation();

      if (!team7) refreshPostFrames();
      if (gate_fail_only) {
        if (!team7) {
          if (isValidationProject()) setPostShowParticlesOnly();
          if (frame_box_ && frame_box_->count() > 0) {
            frame_box_->blockSignals(true);
            frame_box_->setCurrentIndex(frame_box_->count() - 1);
            frame_box_->blockSignals(false);
            if (frame_slider_) {
              frame_slider_->blockSignals(true);
              frame_slider_->setValue(frame_box_->count() - 1);
              frame_slider_->blockSignals(false);
            }
            loadCurrentPostFrame();
          }
          if (main_tabs_) main_tabs_->setCurrentIndex(2);
        } else if (main_tabs_) {
          main_tabs_->setCurrentIndex(1);
        }
        if (run_status_) run_status_->setText(QStringLiteral("(验收未过门槛)"));
        showValidationReportSummary(current_run_dir_);
        QMessageBox::warning(
            this, QStringLiteral("求解完成 · 验收未过门槛"),
            QStringLiteral("求解器已正常跑完，但文献对比未通过门槛（进程 exit=%1，非崩溃）。\n"
                           "结果目录:\n%2\n%3%4")
                .arg(code)
                .arg(current_run_dir_.isEmpty() ? QStringLiteral("(未知)") : current_run_dir_)
                .arg(team7 ? QStringLiteral("TEAM7 不展示粒子云图；请看验收摘要与 metrics/。\n")
                           : QStringLiteral("后处理时间步数: %1\n已切到「后处理」；曲线见 metrics/ 与后处理「曲线」页。\n")
                                 .arg(post_steps_.size()))
                .arg(gate_extra));
      } else {
        if (run_status_) run_status_->setText(QStringLiteral("(异常退出)"));
        QMessageBox::critical(
            this, QStringLiteral("计算异常退出"),
            QStringLiteral("计算未正常结束（exit=%1）。\n请查看「计算」页日志。\nrun_dir=%2%3")
                .arg(code)
                .arg(current_run_dir_)
                .arg(gate_extra));
      }
    }
  }
  Q_UNUSED(was_prepare);
  Q_UNUSED(was_run);
}

void MainWindow::refreshPostFrames() {
  QString dir = current_run_dir_;
  if (dir.isEmpty()) {
    const QString runs = QDir(project_.projectDir()).filePath(QStringLiteral("runs"));
    const auto subs = QDir(runs).entryList(QDir::Dirs | QDir::NoDotAndDotDot, QDir::Time);
    if (!subs.isEmpty()) dir = QDir(runs).filePath(subs.first());
  }
  QStringList raw;
  if (!dir.isEmpty()) {
    current_run_dir_ = dir;
    const QString index_path = QDir(dir).filePath(QStringLiteral("result-index.json"));
    if (QFileInfo::exists(index_path)) {
      QFile f(index_path);
      if (f.open(QIODevice::ReadOnly)) {
        const auto o = QJsonDocument::fromJson(f.readAll()).object();
        for (const auto &v : o.value(QStringLiteral("frames")).toArray()) {
          raw << QDir(dir).filePath(v.toString());
        }
      }
    }
    if (raw.isEmpty()) {
      QDir frames(QDir(dir).filePath(QStringLiteral("frames")));
      for (const auto &n : frames.entryList(QStringList() << QStringLiteral("*.vtp"), QDir::Files, QDir::Name))
        raw << frames.filePath(n);
    }
  }
  rebuildPostFrameIndex(raw);
  loadPostCurvesFromRunDir(current_run_dir_);
  if (!current_run_dir_.isEmpty()) showValidationReportSummary(current_run_dir_);
}

bool MainWindow::isIgnoredPostVtpName(const QString &fileName) {
  const QString l = fileName.toLower();
  return l.contains(QStringLiteral("shapesph")) || l.contains(QStringLiteral("domain")) ||
         l.startsWith(QStringLiteral("display_"));
}

QString MainWindow::postSeriesKey(const QString &fileName, qint64 *step_out) {
  // GlassBody_ite_0000000123.vtp -> series GlassBody, step 123
  // Rotor_ite_45.vtp -> Rotor
  QString base = fileName;
  if (base.endsWith(QStringLiteral(".vtp"), Qt::CaseInsensitive)) base.chop(4);
  QRegularExpression re(QStringLiteral(R"((.+)_ite_0*(\d+)$)"));
  const auto m = re.match(base);
  if (m.hasMatch()) {
    if (step_out) *step_out = m.captured(2).toLongLong();
    return m.captured(1);
  }
  // fallback: trailing _digits
  QRegularExpression re2(QStringLiteral(R"((.+?)_0*(\d+)$)"));
  const auto m2 = re2.match(base);
  if (m2.hasMatch()) {
    if (step_out) *step_out = m2.captured(2).toLongLong();
    return m2.captured(1);
  }
  if (step_out) *step_out = -1;
  return base;
}

void MainWindow::rebuildPostFrameIndex(const QStringList &paths) {
  post_frames_.clear();
  post_steps_.clear();
  post_series_.clear();
  post_series_order_.clear();
  frame_box_->clear();
  if (frame_tree_) frame_tree_->clear();

  QSet<qint64> step_set;
  for (const auto &fp : paths) {
    const QString name = QFileInfo(fp).fileName();
    if (isIgnoredPostVtpName(name)) continue;
    qint64 step = -1;
    const QString series = postSeriesKey(name, &step);
    // Validation / one-shot dumps often lack *_ite_NNNN; still show as a single frame.
    if (step < 0) step = 0;
    post_series_[series].push_back({step, fp});
    step_set.insert(step);
    post_frames_ << fp;  // for all-frames color scan
  }
  // stable series order: GlassBody first, then Rotor/paddle, then others
  auto rank = [](const QString &s) {
    const QString l = s.toLower();
    if (l.contains(QStringLiteral("glass")) || l.contains(QStringLiteral("melt"))) return 0;
    if (l.contains(QStringLiteral("rotor")) || l.contains(QStringLiteral("paddle"))) return 1;
    return 2;
  };
  post_series_order_ = post_series_.keys();
  std::sort(post_series_order_.begin(), post_series_order_.end(),
            [&](const QString &a, const QString &b) {
              const int ra = rank(a), rb = rank(b);
              if (ra != rb) return ra < rb;
              return a < b;
            });
  for (auto &ser : post_series_order_) {
    auto &vec = post_series_[ser];
    std::sort(vec.begin(), vec.end(),
              [](const QPair<qint64, QString> &a, const QPair<qint64, QString> &b) { return a.first < b.first; });
  }
  post_steps_ = QVector<qint64>::fromList(step_set.values());
  std::sort(post_steps_.begin(), post_steps_.end());
  // Cap timeline length so client UI stays responsive (e.g. Zheng used to dump 1000+ frames).
  constexpr int kMaxPostSteps = 120;
  if (post_steps_.size() > kMaxPostSteps) {
    QVector<qint64> kept;
    kept.reserve(kMaxPostSteps);
    const int n = post_steps_.size();
    for (int i = 0; i < kMaxPostSteps; ++i) {
      const int idx = (i == kMaxPostSteps - 1) ? (n - 1) : (i * (n - 1)) / (kMaxPostSteps - 1);
      const qint64 st = post_steps_.at(idx);
      if (kept.isEmpty() || kept.last() != st) kept.push_back(st);
    }
    post_steps_ = kept;
    statusBar()->showMessage(
        QStringLiteral("后处理时间步过多，已抽稀显示为 %1 帧（首末保留）").arg(post_steps_.size()), 8000);
  }

  if (post_steps_.isEmpty()) {
    if (frame_tree_) {
      auto *empty = new QTreeWidgetItem(frame_tree_);
      empty->setText(0, QStringLiteral("(暂无粒子帧：需求解器写出 *_ite_*.vtp；已忽略 ShapeSPH/Domain)"));
      empty->setData(0, Qt::UserRole, -1);
    }
    frame_slider_->setRange(0, 0);
    if (frame_jump_spin_) frame_jump_spin_->setMaximum(1);
    post_geom_loaded_ = false;
    return;
  }

  const QString series_tip = post_series_order_.join(QStringLiteral(" + "));
  QTreeWidgetItem *root = nullptr;
  if (frame_tree_) {
    root = new QTreeWidgetItem(frame_tree_);
    root->setText(0, QStringLiteral("%1（%2 步）").arg(series_tip).arg(post_steps_.size()));
    root->setData(0, Qt::UserRole, -1);
    root->setExpanded(false);  // 默认收起，点 + 展开
  }
  for (int i = 0; i < post_steps_.size(); ++i) {
    const qint64 st = post_steps_.at(i);
    const QString label = QStringLiteral("帧 %1/%2 · ite=%3").arg(i + 1).arg(post_steps_.size()).arg(st);
    frame_box_->addItem(QStringLiteral("%1 | %2").arg(series_tip, label), QVariant::fromValue(st));
    if (root) {
      auto *child = new QTreeWidgetItem(root);
      child->setText(0, label);
      child->setData(0, Qt::UserRole, i);
    }
  }

  frame_slider_->setRange(0, qMax(0, post_steps_.size() - 1));
  if (frame_jump_spin_) {
    frame_jump_spin_->setMaximum(qMax(1, post_steps_.size()));
    frame_jump_spin_->setValue(1);
  }
  post_geom_loaded_ = false;
  if (frame_box_->count() > 0) {
    frame_box_->blockSignals(true);
    frame_box_->setCurrentIndex(0);
    frame_box_->blockSignals(false);
    scheduleLoadCurrentPostFrame();
  }
}

void MainWindow::onPostFrameChanged(int index) {
  if (index < 0 || index >= post_steps_.size()) return;
  frame_slider_->blockSignals(true);
  frame_slider_->setValue(index);
  frame_slider_->blockSignals(false);
  if (frame_jump_spin_) {
    frame_jump_spin_->blockSignals(true);
    frame_jump_spin_->setValue(index + 1);
    frame_jump_spin_->blockSignals(false);
  }
  scheduleLoadCurrentPostFrame();
}

void MainWindow::jumpPostFirstFrame() {
  if (frame_box_ && frame_box_->count() > 0) frame_box_->setCurrentIndex(0);
}

void MainWindow::jumpPostLastFrame() {
  if (frame_box_ && frame_box_->count() > 0) frame_box_->setCurrentIndex(frame_box_->count() - 1);
}

void MainWindow::jumpPostFrameBySpin() {
  if (!frame_jump_spin_ || !frame_box_ || frame_box_->count() == 0) return;
  const int idx = qBound(1, frame_jump_spin_->value(), frame_box_->count()) - 1;
  frame_box_->setCurrentIndex(idx);
}

void MainWindow::scheduleLoadCurrentPostFrame() {
  if (!post_frame_timer_) {
    loadCurrentPostFrame();
    return;
  }
  setBusyProgress(true, QStringLiteral("加载帧…"), -1);
  post_frame_timer_->start();
}

void MainWindow::loadCurrentPostFrame() {
  const int i = frame_box_ ? frame_box_->currentIndex() : -1;
  if (i < 0 || i >= post_steps_.size()) {
    setBusyProgress(false);
    return;
  }
  if (post_loading_) return;
  post_loading_ = true;
  const qint64 step = post_steps_.at(i);
  setBusyProgress(true, QStringLiteral("加载帧 %1/%2 (ite=%3)…").arg(i + 1).arg(post_steps_.size()).arg(step), -1);
  QApplication::processEvents(QEventLoop::ExcludeUserInputEvents);

  const QString keep_field = post_color_field_.isEmpty() && post_field_
                                 ? post_field_->currentData().toString()
                                 : post_color_field_;
  const bool keep_cam = view_post_->particleCount() > 0 || post_geom_loaded_;

  if (post_geom_tree_) {
    for (int r = 0; r < post_geom_tree_->topLevelItemCount(); ++r) {
      auto *it = post_geom_tree_->topLevelItem(r);
      if (!it) continue;
      const QString key = it->data(0, Qt::UserRole).toString();
      if (!key.isEmpty()) post_visibility_[key] = (it->checkState(0) == Qt::Checked);
    }
  }

  view_post_->clearParticles();

  if (!post_geom_loaded_) {
    view_post_->clearGeometry();
    post_geom_tree_->blockSignals(true);
    post_geom_tree_->clear();
    for (const auto &c : kColors) {
      const QString role = QString::fromUtf8(c.role);
      const QString gp = project_.roleStl(role);
      if (gp.isEmpty() || !QFileInfo::exists(gp)) continue;
      if (!project_.stirringEnabled() && role.startsWith(QStringLiteral("paddle"))) continue;
      view_post_->loadGeometry(gp, role, c.r, c.g, c.b, c.a * 0.5);
      const bool default_on = (role != QStringLiteral("thermocouple"));
      const bool on = post_visibility_.contains(role) ? post_visibility_.value(role) : default_on;
      post_visibility_[role] = on;
      auto *item = new QTreeWidgetItem(post_geom_tree_);
      item->setFlags(item->flags() | Qt::ItemIsUserCheckable);
      item->setCheckState(0, on ? Qt::Checked : Qt::Unchecked);
      item->setText(0, QString::fromUtf8(c.label));
      item->setText(1, roleFileName(project_, role));
      item->setData(0, Qt::UserRole, role);
      view_post_->setGeometryVisible(role, on);
    }
    post_geom_tree_->blockSignals(false);
    post_geom_loaded_ = true;
  }

  // Apply geometry visibility with display mode
  for (const auto &role : view_post_->geometryNames()) {
    const bool default_on = (role != QStringLiteral("thermocouple"));
    const bool checked = post_visibility_.contains(role) ? post_visibility_.value(role) : default_on;
    const bool on = (post_display_mode_ != 1) && checked;
    view_post_->setGeometryVisible(role, on);
  }

  post_color_field_ = keep_field;
  QStringList loaded_series;
  for (const auto &ser : post_series_order_) {
    const auto &vec = post_series_.value(ser);
    QString path;
    // Exact step, else nearest earlier frame for that body (Wall often only at ite=0).
    qint64 best_st = -1;
    for (const auto &pr : vec) {
      if (pr.first == step) {
        path = pr.second;
        best_st = pr.first;
        break;
      }
      if (pr.first <= step && pr.first >= best_st) {
        best_st = pr.first;
        path = pr.second;
      }
    }
    if (path.isEmpty() && !vec.isEmpty()) path = vec.last().second;
    if (path.isEmpty()) continue;
    view_post_->loadParticles(path, ser);
    loaded_series << ser;
  }
  // Auto particle radius from spacing (Zheng 2D: default 5mm looks like empty black).
  if (post_radius_ && !loaded_series.isEmpty()) {
    const double spacing = view_post_->estimateParticleSpacing();
    if (spacing > 0) {
      const double suggest = std::clamp(0.45 * spacing, 1e-4, 0.05);
      if (post_radius_->value() < 0.2 * spacing || post_radius_->value() > 2.5 * spacing) {
        post_radius_->blockSignals(true);
        post_radius_->setValue(suggest);
        post_radius_->blockSignals(false);
        if (post_radius_slider_) {
          post_radius_slider_->blockSignals(true);
          post_radius_slider_->setValue(qBound(1, static_cast<int>(suggest * 10000), 200));
          post_radius_slider_->blockSignals(false);
        }
      }
    }
  }
  view_post_->setParticleRadius(post_radius_->value());
  view_post_->setColorField(keep_field, !post_legend_locked_);
  if (post_legend_locked_) view_post_->setLegendRange(post_legend_min_, post_legend_max_);
  if (post_clip_ && post_clip_->currentIndex() > 0) {
    view_post_->setClipEnabled(true);
    view_post_->setClipAxis(post_clip_->currentIndex() - 1);
    if (post_clip_frac_) view_post_->setClipOriginFraction(post_clip_frac_->value() / 100.0);
  }

  // Particle rows per series
  if (post_geom_tree_) {
    post_geom_tree_->blockSignals(true);
    // remove old particle rows
    for (int r = post_geom_tree_->topLevelItemCount() - 1; r >= 0; --r) {
      auto *it = post_geom_tree_->topLevelItem(r);
      if (!it) continue;
      const QString key = it->data(0, Qt::UserRole).toString();
      if (key.startsWith(QStringLiteral("__post_particles"))) delete it;
    }
    for (const auto &ser : loaded_series) {
      const QString key = QStringLiteral("__post_particles__/%1").arg(ser);
      const bool checked = post_visibility_.contains(key)
                               ? post_visibility_.value(key)
                               : post_visibility_.value(QStringLiteral("__post_particles__"), true);
      post_visibility_[key] = checked;
      const bool on = (post_display_mode_ != 0) && checked;
      auto *pitem = new QTreeWidgetItem(post_geom_tree_);
      pitem->setFlags(pitem->flags() | Qt::ItemIsUserCheckable);
      pitem->setCheckState(0, checked ? Qt::Checked : Qt::Unchecked);
      pitem->setText(0, QStringLiteral("粒子·%1").arg(ser));
      pitem->setText(1, QStringLiteral("ite=%1").arg(step));
      pitem->setData(0, Qt::UserRole, key);
      view_post_->setParticleVisible(ser, on);
    }
    post_geom_tree_->blockSignals(false);
  }

  if (!keep_cam) view_post_->resetCamera();
  else view_post_->render();
  post_loading_ = false;
  setBusyProgress(false);
}

void MainWindow::openRunDirectory() {
  QString start = current_run_dir_;
  if (start.isEmpty()) start = QDir(project_.projectDir()).filePath(QStringLiteral("runs"));
  const QString path = QFileDialog::getExistingDirectory(this, QStringLiteral("打开结果目录"), start);
  if (path.isEmpty()) return;
  current_run_dir_ = path;
  refreshPostFrames();
}

void MainWindow::loadVtpFile() {
  const QString path = QFileDialog::getOpenFileName(
      this, QStringLiteral("加载粒子 VTP / 背景网格 VTI"), current_run_dir_,
      QStringLiteral("VTK (*.vtp *.vti);;粒子 VTP (*.vtp);;背景网格 VTI (*.vti)"));
  if (path.isEmpty()) return;
  view_post_->loadParticles(path, QFileInfo(path).fileName());
  view_post_->setParticleRadius(post_radius_->value());
  view_post_->resetCamera();
}

void MainWindow::openInParaView() {
  QString target = current_run_dir_;
  if (!target.isEmpty()) {
    const QString pvd = QDir(target).filePath(QStringLiteral("results.pvd"));
    if (QFileInfo::exists(pvd)) target = pvd;
    else {
      QDir frames(QDir(target).filePath(QStringLiteral("frames")));
      const auto vtps = frames.entryList(QStringList() << QStringLiteral("*.vtp"), QDir::Files, QDir::Name);
      if (!vtps.isEmpty()) target = frames.filePath(vtps.first());
    }
  }
  if (target.isEmpty()) {
    QMessageBox::information(this, QStringLiteral("ParaView"), QStringLiteral("请先选择结果目录或加载帧"));
    return;
  }

  auto tryStart = [&](const QString &bin) -> bool {
    if (bin.isEmpty() || !QFileInfo::exists(bin)) return false;
    return QProcess::startDetached(bin, {target});
  };

  if (!paraview_path_.isEmpty() && tryStart(paraview_path_)) return;

  const QString which = QStandardPaths::findExecutable(QStringLiteral("paraview"));
  if (tryStart(which)) {
    paraview_path_ = which;
    return;
  }
  for (const auto &cand : {
           QStringLiteral("/usr/bin/paraview"), QStringLiteral("/usr/local/bin/paraview"),
           QStringLiteral("/opt/paraview/bin/paraview"),
           QString::fromLocal8Bit(qgetenv("HOME")) + QStringLiteral("/ParaView/bin/paraview")}) {
    if (tryStart(cand)) {
      paraview_path_ = cand;
      return;
    }
  }

  const QString picked = QFileDialog::getOpenFileName(
      this, QStringLiteral("选择 ParaView 可执行文件"), QDir::homePath(),
      QStringLiteral("可执行文件 (*);;All (*)"));
  if (picked.isEmpty()) {
    QMessageBox::warning(this, QStringLiteral("ParaView"),
                         QStringLiteral("未找到 ParaView。请安装后重试，或手动选择可执行文件。"));
    return;
  }
  if (tryStart(picked)) {
    paraview_path_ = picked;
    return;
  }
  QMessageBox::warning(this, QStringLiteral("ParaView"), QStringLiteral("无法启动: %1").arg(picked));
}

QString MainWindow::defaultProjectName(bool stirring) const {
  return stirring ? QStringLiteral("机械搅拌") : QStringLiteral("自然对流");
}

QString MainWindow::userProjectsRoot() const {
  const QString root = linuxSrcRoot();
  if (root.isEmpty()) return QDir::home().filePath(QStringLiteral("ColdCrucible_Projects"));
  return QDir(root).filePath(QStringLiteral("user_projects"));
}

bool MainWindow::projectNamePathConflict(const QString &name, QString *conflict_path) const {
  const QString n = name.trimmed();
  if (n.isEmpty()) return false;
  const QString abs = QDir(userProjectsRoot()).absoluteFilePath(n);
  if (!QFileInfo::exists(abs)) return false;
  const QString cur = QFileInfo(project_.projectDir()).absoluteFilePath();
  if (QFileInfo(abs).absoluteFilePath() == cur) return false;
  if (conflict_path) *conflict_path = QFileInfo(abs).absoluteFilePath();
  return true;
}

void MainWindow::applyElectromagneticHeatingDefaults() {
  // 产品工况：频率默认 100 kHz。
  // 电流未实测确认：填入演示假定电流 800 A 作 EM 种子（写入 case，供 --coil-current）。
  // 熔体入热由「熔体吸收功率」经 spatial_frozen_q / --target-power 控制。
  constexpr double kClientFreqHz = 100000.0;
  constexpr double kDemoCurrentA = 800.0;
  // 自然对流出厂 18 kW；搅拌切换到 EM 时若功率仍为 0 也先填 18（用户可再改）。
  constexpr double kAssumedAbsorbKw = 18.0;
  if (freq_spin_ && freq_spin_->value() <= 0.0) freq_spin_->setValue(kClientFreqHz);
  if (freq_spin_ && freq_spin_->value() < 1000.0) freq_spin_->setValue(kClientFreqHz);
  if (current_spin_ && current_spin_->value() <= 0.0) current_spin_->setValue(kDemoCurrentA);
  if (power_kw_ && power_kw_->value() <= 0.0) power_kw_->setValue(kAssumedAbsorbKw);
  if (statusBar()) {
    statusBar()->showMessage(
        QStringLiteral("电磁加热默认：f=%1 Hz，I=%2 A（假定种子），P=%3 kW（吸收功率→target-power）")
            .arg(freq_spin_ ? freq_spin_->value() : kClientFreqHz, 0, 'f', 0)
            .arg(current_spin_ ? current_spin_->value() : kDemoCurrentA, 0, 'f', 1)
            .arg(power_kw_ ? power_kw_->value() : kAssumedAbsorbKw, 0, 'f', 1),
        8000);
  }
}

void MainWindow::applyHeatingModeUi() {
  // 无加热：功率/线圈/σ 不可用。
  // 规定体积热 / 搅拌 ASSUMED：只需目标热功率；频率/电流/σ 灰显。
  // 电磁加热：功率 + 频率 + 电流 + σ 均可编辑。
  if (!heat_mode_) return;
  if (isFrenchStirringValidation()) {
    if (power_kw_) {
      power_kw_->setEnabled(true);
      power_kw_->setToolTip(QStringLiteral("目标吸收功率 → --target-absorbed-power（法国搅拌 EM）。"));
    }
    if (freq_spin_) {
      freq_spin_->setEnabled(true);
      freq_spin_->setToolTip(QStringLiteral("线圈频率 → --frequency。"));
    }
    if (current_spin_) current_spin_->setEnabled(false);
    return;
  }
  if (isValidationProject()) return;
  const QString mode = heat_mode_->currentData().toString();
  const bool em =
      (mode == QStringLiteral("spatial_frozen_q") || mode == QStringLiteral("fixed_absorbed_power"));
  const bool prescribed =
      (mode == QStringLiteral("prescribed_volume_heat") || mode == QStringLiteral("assumed_volumetric"));
  const bool has_heat = em || prescribed;

  if (power_kw_) {
    power_kw_->setEnabled(has_heat);
    power_kw_->setToolTip(
        has_heat
            ? (em ? QStringLiteral("目标吸收功率 → --target-absorbed-power（自然对流 默认 18 kW，ASSUMED）。")
                  : QStringLiteral("目标热功率 → --heat-power（机械搅拌默认 15 kW，ASSUMED；Q CSV 只定形状）。"))
            : QStringLiteral("当前为「无加热 / 等温」，不使用吸收功率。"));
  }
  if (freq_spin_) {
    freq_spin_->setEnabled(em);
    freq_spin_->setToolTip(em ? QStringLiteral("线圈频率（默认 100 kHz）。")
                              : QStringLiteral("仅「电磁加热」可改。"));
  }
  if (current_spin_) {
    current_spin_->setEnabled(em);
    current_spin_->setToolTip(em ? QStringLiteral("线圈电流演示种子（默认 800 A）；入热仍由吸收功率控制。")
                                 : QStringLiteral("仅「电磁加热」可改。"));
  }
  if (sigma_spin_) {
    sigma_spin_->setEnabled(em);
    sigma_spin_->setToolTip(em ? QStringLiteral("熔体电导率 σ，参与电磁加热空间热源。")
                               : QStringLiteral("仅「电磁加热」使用；其它加热模式灰显（数值仍保存在 case）。"));
  }
  if (heating_note_) {
    if (em) {
      heating_note_->setText(
          QStringLiteral("电磁加热（ASSUMED）：目标吸收功率 + 周期 EM；界面勿标文献 PASS。"));
    } else if (prescribed) {
      heating_note_->setText(
          QStringLiteral("搅拌目标热（ASSUMED）：只使用「熔体吸收功率」/ heat-power；Q 形状 CSV 不定总功率。"));
    } else {
      heating_note_->setText(
          QStringLiteral("无加热 / 等温：吸收功率、线圈频率/电流、电导率均不可用（已灰显）。"));
    }
  }
}

void MainWindow::applyPaddleModeUi() {
  const bool stir = case_allows_stir_toggle_ && project_.stirringEnabled();
  if (paddle_mode_box_) {
    paddle_mode_box_->setVisible(stir);
    paddle_mode_box_->setEnabled(stir);
  }
  if (paddle_mode_label_) paddle_mode_label_->setVisible(stir);
  const bool elastic =
      stir && paddle_mode_box_ &&
      paddle_mode_box_->currentData().toString() == QStringLiteral("elastic_driven");
  if (paddle_constitutive_box_) {
    paddle_constitutive_box_->setVisible(elastic);
    paddle_constitutive_box_->setEnabled(elastic);
  }
  if (paddle_constitutive_label_) paddle_constitutive_label_->setVisible(elastic);
  if (paddle_young_spin_) {
    paddle_young_spin_->setVisible(elastic);
    paddle_young_spin_->setEnabled(elastic);
  }
  if (paddle_young_label_) paddle_young_label_->setVisible(elastic);
  if (!stir || !paddle_mode_box_ || !heat_mode_) return;
  const bool rigid = paddle_mode_box_->currentData().toString() == QStringLiteral("prescribed_rigid_rotation");
  // Soft-suggest heating mode when user switches paddle mode (do not fight explicit EM choices).
  const QString hm = heat_mode_->currentData().toString();
  if (rigid && (hm == QStringLiteral("prescribed_volume_heat") || hm == QStringLiteral("none"))) {
    const int i = heat_mode_->findData(QStringLiteral("assumed_volumetric"));
    if (i >= 0) heat_mode_->setCurrentIndex(i);
  } else if (!rigid && (hm == QStringLiteral("assumed_volumetric") || hm == QStringLiteral("none"))) {
    const int i = heat_mode_->findData(QStringLiteral("prescribed_volume_heat"));
    if (i >= 0) heat_mode_->setCurrentIndex(i);
  }
  applyHeatingModeUi();
}

void MainWindow::applyCoolingBoundaryPreset(bool fill_defaults) {
  if (!cooling_mode_) return;
  if (isFrenchStirringValidation()) {
    // 法国搅拌：换热/发射率始终可改，不套产品 NC 冷却预设。
    for (auto *w : {h_side_spin_, h_bottom_spin_, h_free_spin_, emissivity_spin_, t_cool_spin_}) {
      if (w) w->setEnabled(true);
    }
    if (cooling_note_) {
      cooling_note_->setVisible(true);
      cooling_note_->setText(
          QStringLiteral("冷坩埚搅拌 EM：侧/底/自由面换热与 ε 写入 --h-side/--h-bottom/--h-free/--emissivity。"));
    }
    return;
  }
  const QString mode = cooling_mode_->currentData().toString();
  const bool robin = (mode == QStringLiteral("french_natural"));
  for (auto *w : {h_side_spin_, h_bottom_spin_, h_free_spin_, emissivity_spin_, t_cool_spin_}) {
    if (w) w->setEnabled(robin);
  }
  if (fill_defaults) {
    if (mode == QStringLiteral("french_natural")) {
      // 与出厂自然对流 case.json 一致（工程 ASSUMED，非文献 PASS）。
      if (h_side_spin_) h_side_spin_->setValue(70.0);
      if (h_bottom_spin_) h_bottom_spin_->setValue(35.0);
      if (h_free_spin_) h_free_spin_->setValue(10.0);
      if (emissivity_spin_) emissivity_spin_->setValue(0.4);
      if (t_cool_spin_) t_cool_spin_->setValue(300.0);
    } else if (mode == QStringLiteral("adiabatic")) {
      if (h_side_spin_) h_side_spin_->setValue(0.0);
      if (h_bottom_spin_) h_bottom_spin_->setValue(0.0);
      if (h_free_spin_) h_free_spin_->setValue(0.0);
      if (emissivity_spin_) emissivity_spin_->setValue(0.0);
    } else {  // isothermal_wall
      if (h_side_spin_) h_side_spin_->setValue(0.0);
      if (h_bottom_spin_) h_bottom_spin_->setValue(0.0);
      if (h_free_spin_) h_free_spin_->setValue(0.0);
      if (emissivity_spin_) emissivity_spin_->setValue(0.0);
    }
  }
  if (cooling_note_) {
    // 产品要求：文献水冷项不跟长注释；绝热/等温壁保留一行短说明。
    if (mode == QStringLiteral("french_natural")) {
      cooling_note_->clear();
      cooling_note_->setVisible(false);
    } else if (mode == QStringLiteral("adiabatic")) {
      cooling_note_->setVisible(true);
      cooling_note_->setText(
          QStringLiteral("绝热：关闭壁面/自由面散热，保留电磁加热与导热。演示升温请选此项。"));
    } else {
      cooling_note_->setVisible(true);
      cooling_note_->setText(
          QStringLiteral("等温壁：边界粒子钉在初始温度 T0。内部仍可因焦耳热出现温差。"));
    }
  }
}

void MainWindow::applyDefaultProjectNameIfNeeded(bool stirring) {
  const QString def = defaultProjectName(stirring);
  if (project_name_edit_) project_name_edit_->setText(def);
  project_.setProjectName(def);
}

void MainWindow::setBusyProgress(bool on, const QString &text, int pct) {
  if (busy_label_) {
    busy_label_->setVisible(on && !text.isEmpty());
    if (on) busy_label_->setText(text);
  }
  if (busy_bar_) {
    busy_bar_->setVisible(on);
    if (!on) return;
    if (pct < 0) {
      busy_bar_->setRange(0, 0);  // busy
    } else {
      busy_bar_->setRange(0, 100);
      busy_bar_->setValue(pct);
    }
  }
}

bool MainWindow::ensurePostGeometryLoaded() { return post_geom_loaded_; }
