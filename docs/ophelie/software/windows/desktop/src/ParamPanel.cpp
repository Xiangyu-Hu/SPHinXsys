#include "ParamPanel.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QFrame>
#include <QHBoxLayout>
#include <QJsonArray>
#include <QJsonObject>
#include <QLabel>
#include <QPushButton>
#include <QScrollArea>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QTabWidget>
#include <QtGlobal>
#include <QVBoxLayout>
#include <QWidget>

ParamPanel::ParamPanel(QWidget *parent) : QWidget(parent) {
    auto *root = new QVBoxLayout(this);
    root->setContentsMargins(0, 0, 0, 0);

    modeHint_ = new QLabel(QString::fromUtf8("仿真参数"), this);
    modeHint_->setWordWrap(true);
    root->addWidget(modeHint_);

    tabs_ = new QTabWidget(this);

    // ---- Basic ----
    auto *basic = new QWidget(tabs_);
    basicForm_ = new QFormLayout(basic);
    meltHeightMm_ = addDouble(basicForm_, QString::fromUtf8("液位"), 10.0, 500.0, 1, 1.0, " mm");
    t0K_ = addDouble(basicForm_, QString::fromUtf8("初始温度"), 200.0, 2500.0, 1, 10.0, " K");
    heatMode_ = new QComboBox(basic);
    heatMode_->addItem(QString::fromUtf8("电磁加热（冻结空间焦耳热）"), "em_frozen_q");
    heatMode_->addItem(QString::fromUtf8("均匀体积热（规定功率）"), "uniform_heat");
    heatMode_->addItem(QString::fromUtf8("对照：等温无热源"), "smoke_zero_q");
    basicForm_->addRow(QString::fromUtf8("加热模式"), heatMode_);
    powerKw_ = addDouble(basicForm_, QString::fromUtf8("熔体吸收功率"), 0.0, 500.0, 1, 1.0, " kW");
    heatNote_ = new QLabel(basic);
    heatNote_->setWordWrap(true);
    heatNote_->setStyleSheet("color:#555;");
    basicForm_->addRow(QString(), heatNote_);
    hSide_ = addDouble(basicForm_, QString::fromUtf8("侧壁换热 h_side"), 0.0, 5000.0, 1, 1.0, " W/m²K");
    hSide_->setValue(70.0);
    hBottom_ = addDouble(basicForm_, QString::fromUtf8("底部换热 h_bottom"), 0.0, 5000.0, 1, 1.0, " W/m²K");
    hBottom_->setValue(35.0);
    hFree_ = addDouble(basicForm_, QString::fromUtf8("自由面换热 h_free"), 0.0, 5000.0, 1, 1.0, " W/m²K");
    hFree_->setValue(10.0);
    emissivity_ = addDouble(basicForm_, QString::fromUtf8("辐射发射率 ε"), 0.0, 1.0, 3, 0.05, "");
    emissivity_->setValue(0.4);
    rpm_ = addDouble(basicForm_, QString::fromUtf8("转速"), 0.0, 3000.0, 1, 1.0, " rpm");
    spinDir_ = new QComboBox(basic);
    spinDir_->addItem(QString::fromUtf8("顺时针"), "cw");
    spinDir_->addItem(QString::fromUtf8("逆时针"), "ccw");
    basicForm_->addRow(QString::fromUtf8("旋向"), spinDir_);
    paddleElasticBox_ = new QComboBox(basic);
    paddleElasticBox_->addItem(QString::fromUtf8("刚体桨（默认）"), "rigid");
    paddleElasticBox_->addItem(QString::fromUtf8("弹性桨（高级）"), "elastic");
    paddleElasticBox_->setToolTip(QString::fromUtf8(
        "刚体：规定转速旋转（产品默认 Doc248 C2r）。\n"
        "弹性：FSI 弹性桨；可选用二次开发本构头文件。"));
    basicForm_->addRow(QString::fromUtf8("搅拌桨类型"), paddleElasticBox_);
    dpMm_ = addDouble(basicForm_, QString::fromUtf8("粒子间距"), 0.5, 50.0, 2, 0.5, " mm");
    endTime_ = addDouble(basicForm_, QString::fromUtf8("模拟时长"), 0.0001, 1.0e6, 4, 0.1, " s");
    stateInterval_ = addDouble(basicForm_, QString::fromUtf8("输出间隔"), 0.0, 1.0e6, 4, 0.1, " s");
    device_ = new QComboBox(basic);
    device_->addItem(QString::fromUtf8("CPU (SYCL)"), QStringLiteral("cpu"));
    device_->addItem(QString::fromUtf8("GPU (SYCL)"), QStringLiteral("gpu"));
    device_->setToolTip(QString::fromUtf8(
        "与顶栏「计算设备」同步。默认 CPU；选 GPU 需本机有可用 SYCL/CUDA 设备。"));
    basicForm_->addRow(QString::fromUtf8("计算设备"), device_);
    tabs_->addTab(basic, QString::fromUtf8("基本"));

    // ---- Material ----
    auto *matScroll = new QScrollArea(tabs_);
    matScroll->setWidgetResizable(true);
    matScroll->setFrameShape(QFrame::NoFrame);
    auto *mat = new QWidget(matScroll);
    matForm_ = new QFormLayout(mat);
    sigma_ = addDouble(matForm_, QString::fromUtf8("电导率 σ"), 0.1, 1.0e8, 2, 1.0, " S/m");
    sigma_->setValue(16.0);
    muPaS_ = addDouble(matForm_, QString::fromUtf8("粘度系数 μ"), 1.0e-4, 1.0e5, 3, 0.1, " Pa·s");
    muPaS_->setValue(14.532);
    buoyancyModel_ = new QComboBox(mat);
    buoyancyModel_->addItem(QString::fromUtf8("Boussinesq（默认）"), "boussinesq");
    buoyancyModel_->addItem(QString::fromUtf8("关闭浮力"), "none");
    buoyancyModel_->addItem(QString::fromUtf8("自定义浮力（二次开发）"), "custom");
    buoyancyModel_->setToolTip(QString::fromUtf8(
        "仅自然对流。自定义：编辑 electromagnetic_ophelie_user_buoyancy.h 后重编 NC 求解器，"
        "再选「自定义浮力」。"));
    matForm_->addRow(QString::fromUtf8("浮力模型"), buoyancyModel_);
    buoyancyNote_ = new QLabel(
        QString::fromUtf8("二次开发：改 user_buoyancy.h → 重编 frozen_q → 选「自定义浮力」。"), mat);
    buoyancyNote_->setWordWrap(true);
    buoyancyNote_->setStyleSheet("color:#555;");
    matForm_->addRow(QString(), buoyancyNote_);

    paddleConstitutive_ = new QComboBox(mat);
    paddleConstitutive_->addItem(QString::fromUtf8("Neo-Hookean（默认）"), "neo_hookean");
    paddleConstitutive_->addItem(QString::fromUtf8("自定义本构（二次开发）"), "custom");
    paddleConstitutive_->setToolTip(QString::fromUtf8(
        "仅弹性桨。自定义：编辑 electromagnetic_ophelie_user_solid.h 后重编 F0/F1。"));
    matForm_->addRow(QString::fromUtf8("桨本构"), paddleConstitutive_);
    constitutiveNote_ = new QLabel(
        QString::fromUtf8("二次开发：改 user_solid.h → 重编 F0/F1 → 选「自定义本构」。"), mat);
    constitutiveNote_->setWordWrap(true);
    constitutiveNote_->setStyleSheet("color:#555;");
    matForm_->addRow(QString(), constitutiveNote_);

    paddleEGPa_ = addDouble(matForm_, QString::fromUtf8("桨弹性模量 E"), 0.1, 1000.0, 1, 10.0, " GPa");
    paddleEGPa_->setValue(200.0);
    paddleRho_ = addDouble(matForm_, QString::fromUtf8("桨密度 ρ"), 100.0, 20000.0, 0, 100.0, " kg/m³");
    paddleRho_->setValue(7900.0);
    paddlePoisson_ = addDouble(matForm_, QString::fromUtf8("桨泊松比 ν"), 0.0, 0.49, 3, 0.01, "");
    paddlePoisson_->setValue(0.30);
    paddleMatNote_ = new QLabel(QString::fromUtf8("桨弹性材料参数仅在「弹性桨」时生效（默认不锈钢 304 室温假定）。"), mat);
    paddleMatNote_->setWordWrap(true);
    paddleMatNote_->setStyleSheet("color:#555;");
    matForm_->addRow(QString(), paddleMatNote_);
    matScroll->setWidget(mat);
    tabs_->addTab(matScroll, QString::fromUtf8("材料"));

    // ---- Geometry ----
    auto *geoScroll = new QScrollArea(tabs_);
    geoScroll->setWidgetResizable(true);
    geoScroll->setFrameShape(QFrame::NoFrame);
    auto *geo = new QWidget(geoScroll);
    geoForm_ = new QFormLayout(geo);
    crucibleGeomMode_ = new QComboBox(geo);
    crucibleGeomMode_->addItem(QString::fromUtf8("导入 STL（展示壳体）"), "stl_display");
    crucibleGeomMode_->addItem(QString::fromUtf8("参数化圆柱（按直径生成熔体）"), "parametric_cylinder");
    geoForm_->addRow(QString::fromUtf8("坩埚几何"), crucibleGeomMode_);
    crucibleDiamMm_ = addDouble(geoForm_, QString::fromUtf8("坩埚内径"), 50.0, 800.0, 1, 1.0, " mm");
    crucibleDiamMm_->setValue(283.0);
    crucibleFixedHint_ = new QLabel(
        QString::fromUtf8("中心固定 (0, 0)，轴向固定 +Z；内底 z=1 mm。\n"
                          "改内径后视窗立即显示半透明目标圆柱，无需额外按钮。\n"
                          "壳体 STL 只作展示、不会随直径变形；"
                          "选「参数化圆柱」再点「生成粒子」才按新直径造熔体粒子。"),
        geo);
    crucibleFixedHint_->setWordWrap(true);
    crucibleFixedHint_->setStyleSheet("color:#555;");
    geoForm_->addRow(QString(), crucibleFixedHint_);
    paddleZMinMm_ = addDouble(geoForm_, QString::fromUtf8("搅拌桨最低点高度"), -50.0, 800.0, 1, 1.0, " mm");
    paddleZMinMm_->setValue(20.0);
    paddleHeightHint_ = new QLabel(geo);
    paddleHeightHint_->setWordWrap(true);
    geoForm_->addRow(QString(), paddleHeightHint_);
    geoScroll->setWidget(geo);
    tabs_->addTab(geoScroll, QString::fromUtf8("几何"));

    // ---- Advanced ----
    auto *advScroll = new QScrollArea(tabs_);
    advScroll->setWidgetResizable(true);
    advScroll->setFrameShape(QFrame::NoFrame);
    auto *adv = new QWidget(advScroll);
    advForm_ = new QFormLayout(adv);
    relaxSteps_ = addInt(advForm_, QString::fromUtf8("松弛步数"), 1, 50000, 10);
    relaxVtpEvery_ = addInt(advForm_, QString::fromUtf8("VTP 写出间隔"), 0, 50000, 5);
    omegaRamp_ = addDouble(advForm_, QString::fromUtf8("转速爬升"), 0.0, 100.0, 4, 0.001, " s");
    c0_ = addDouble(advForm_, QString::fromUtf8("声速 c0"), 1.0, 200.0, 2, 1.0, "");
    clampTop_ = addDouble(advForm_, QString::fromUtf8("顶部夹持带宽"), 0.0, 1.0, 4, 0.01, " m");
    maxWallHours_ = addDouble(advForm_, QString::fromUtf8("最长墙钟"), 0.01, 24.0, 2, 0.1, " h");
    hydroSettle_ = addDouble(advForm_, QString::fromUtf8("静水沉降"), 0.0, 100.0, 4, 0.01, " s");
    writeCheckpoints_ = new QCheckBox(QString::fromUtf8("计算中写入断点（中断后可续算）"), adv);
    writeCheckpoints_->setChecked(true);
    writeCheckpoints_->setToolTip(QString::fromUtf8(
        "自然对流 / 刚体搅拌：按物理时间间隔写 Restart_*.xml（≠ 生成粒子的 Reload）。\n"
        "看日志 [ophelie][restart][checkpoint] wrote Restart step=…"));
    advForm_->addRow(writeCheckpoints_);
    checkpointInterval_ = addDouble(advForm_, QString::fromUtf8("断点间隔（物理时间）"), 0.1, 1.0e5, 2, 0.1, " s");
    checkpointInterval_->setValue(2.0);
    restartStep_ = addInt(advForm_, QString::fromUtf8("续算步号"), 0, 2000000000, 1);
    restartStep_->setValue(0);
    restartStep_->setToolTip(QString::fromUtf8("0=新算；>0 从 Restart_<步号>.xml 续算（自动从旧 runs 拷贝）。"));
    pickCheckpointBtn_ = new QPushButton(QString::fromUtf8("选择已有断点…"), adv);
    pickCheckpointBtn_->setToolTip(QString::fromUtf8("扫描 runs/ 下 Restart_*.xml，选中后填入续算步号。"));
    advForm_->addRow(QString(), pickCheckpointBtn_);
    restartHint_ = new QLabel(
        QString::fromUtf8("Reload（生成粒子）≠ Restart（中途断点）。续算成功日志含 [ophelie][restart] active。"),
        adv);
    restartHint_->setWordWrap(true);
    restartHint_->setStyleSheet("color:#555;");
    advForm_->addRow(QString(), restartHint_);
    advScroll->setWidget(adv);
    tabs_->addTab(advScroll, QString::fromUtf8("高级"));

    root->addWidget(tabs_, 1);

    auto *btns = new QHBoxLayout();
    auto *btnCheck = new QPushButton(QString::fromUtf8("检查输入"), this);
    auto *btnSave = new QPushButton(QString::fromUtf8("保存配置"), this);
    connect(btnCheck, &QPushButton::clicked, this, &ParamPanel::checkRequested);
    connect(btnSave, &QPushButton::clicked, this, &ParamPanel::saveRequested);
    btns->addWidget(btnCheck);
    btns->addWidget(btnSave);
    root->addLayout(btns);

    auto touch = [this]() { emit parametersChanged(); };
    connect(dpMm_, qOverload<double>(&QDoubleSpinBox::valueChanged), this, [this, touch](double mm) {
        emit particleSpacingChanged(mm * 0.001);
        touch();
    });
    for (auto *w : {meltHeightMm_, t0K_, powerKw_, hSide_, hBottom_, hFree_, emissivity_, rpm_, endTime_,
                    stateInterval_, omegaRamp_, c0_, clampTop_, maxWallHours_, hydroSettle_, sigma_, muPaS_,
                    paddleEGPa_, paddleRho_, paddlePoisson_, crucibleDiamMm_, paddleZMinMm_})
        connect(w, qOverload<double>(&QDoubleSpinBox::valueChanged), this, touch);
    connect(meltHeightMm_, qOverload<double>(&QDoubleSpinBox::valueChanged), this, [this](double) {
        updatePaddleHeightHint();
    });
    connect(paddleZMinMm_, qOverload<double>(&QDoubleSpinBox::valueChanged), this, [this](double) {
        updatePaddleHeightHint();
    });
    connect(relaxSteps_, qOverload<int>(&QSpinBox::valueChanged), this, touch);
    connect(relaxVtpEvery_, qOverload<int>(&QSpinBox::valueChanged), this, touch);
    connect(heatMode_, qOverload<int>(&QComboBox::currentIndexChanged), this, [this, touch](int) {
        syncHeatWidgets();
        refreshModeHint();
        touch();
    });
    connect(crucibleGeomMode_, qOverload<int>(&QComboBox::currentIndexChanged), this, [this, touch](int) {
        syncGeometryWidgets();
        touch();
    });
    connect(spinDir_, qOverload<int>(&QComboBox::currentIndexChanged), this, touch);
    connect(device_, qOverload<int>(&QComboBox::currentIndexChanged), this, touch);
    connect(buoyancyModel_, qOverload<int>(&QComboBox::currentIndexChanged), this, touch);
    connect(paddleConstitutive_, qOverload<int>(&QComboBox::currentIndexChanged), this, touch);
    connect(paddleElasticBox_, qOverload<int>(&QComboBox::currentIndexChanged), this, [this, touch](int) {
        syncModeVisibility();
        refreshModeHint();
        touch();
    });
    connect(writeCheckpoints_, &QCheckBox::toggled, this, touch);
    connect(checkpointInterval_, qOverload<double>(&QDoubleSpinBox::valueChanged), this, touch);
    connect(restartStep_, qOverload<int>(&QSpinBox::valueChanged), this, touch);
    connect(pickCheckpointBtn_, &QPushButton::clicked, this, &ParamPanel::pickCheckpointRequested);

    setStirringMode(false, true);
    syncHeatWidgets();
    syncGeometryWidgets();
    updatePaddleHeightHint();
}

QDoubleSpinBox *ParamPanel::addDouble(QFormLayout *form, const QString &label, double min, double max, int decimals,
                                      double step, const QString &suffix) {
    auto *box = new QDoubleSpinBox(form->parentWidget());
    box->setRange(min, max);
    box->setDecimals(decimals);
    box->setSingleStep(step);
    if (!suffix.isEmpty())
        box->setSuffix(suffix);
    form->addRow(label, box);
    return box;
}

QSpinBox *ParamPanel::addInt(QFormLayout *form, const QString &label, int min, int max, int step) {
    auto *box = new QSpinBox(form->parentWidget());
    box->setRange(min, max);
    box->setSingleStep(step);
    form->addRow(label, box);
    return box;
}

void ParamPanel::setFormRowVisible(QFormLayout *form, QWidget *field, bool visible) {
    if (!field)
        return;
    field->setVisible(visible);
    if (form) {
        if (QWidget *label = form->labelForField(field))
            label->setVisible(visible);
    }
}

void ParamPanel::syncModeVisibility() {
    const bool stir = stirring_;
    const bool nc = !stir;
    const bool elastic = stir && paddleIsElastic();

    setFormRowVisible(basicForm_, rpm_, stir);
    setFormRowVisible(basicForm_, spinDir_, stir);
    setFormRowVisible(basicForm_, paddleElasticBox_, stir);
    setFormRowVisible(basicForm_, hSide_, nc);
    setFormRowVisible(basicForm_, hBottom_, nc);
    setFormRowVisible(basicForm_, hFree_, nc);
    setFormRowVisible(basicForm_, emissivity_, nc);

    setFormRowVisible(matForm_, sigma_, nc);
    setFormRowVisible(matForm_, muPaS_, nc);
    setFormRowVisible(matForm_, buoyancyModel_, nc);
    if (buoyancyNote_)
        buoyancyNote_->setVisible(nc);

    setFormRowVisible(matForm_, paddleConstitutive_, elastic);
    if (constitutiveNote_)
        constitutiveNote_->setVisible(elastic);
    setFormRowVisible(matForm_, paddleEGPa_, elastic);
    setFormRowVisible(matForm_, paddleRho_, elastic);
    setFormRowVisible(matForm_, paddlePoisson_, elastic);
    if (paddleMatNote_)
        paddleMatNote_->setVisible(elastic);

    setFormRowVisible(geoForm_, paddleZMinMm_, stir);
    if (paddleHeightHint_)
        paddleHeightHint_->setVisible(stir);
    if (crucibleFixedHint_) {
        crucibleFixedHint_->setText(
            stir ? QString::fromUtf8(
                       "中心固定 (0, 0)，轴向固定 +Z；内底 z=1 mm。\n"
                       "改内径后视窗立即显示半透明目标圆柱。\n"
                       "壳体 STL 只作展示；改桨最低点高度会即时平移桨预览，"
                       "点「生成粒子」才写入 Reload。")
                 : QString::fromUtf8(
                       "中心固定 (0, 0)，轴向固定 +Z；内底 z=1 mm。\n"
                       "改内径后视窗立即显示半透明目标圆柱。\n"
                       "壳体 STL 只作展示；选「参数化圆柱」再点「生成粒子」才按新直径造熔体粒子。\n"
                       "自然对流工况无搅拌桨高度参数。"));
    }

    setFormRowVisible(advForm_, omegaRamp_, stir);
    setFormRowVisible(advForm_, c0_, stir);
    setFormRowVisible(advForm_, clampTop_, stir);
    setFormRowVisible(advForm_, maxWallHours_, stir);
    setFormRowVisible(advForm_, hydroSettle_, nc);
    // RestartIO: NC + rigid stir (elastic F0/F1 currently has no RestartIO in solver).
    const bool restartUi = nc || (stir && !elastic);
    if (writeCheckpoints_)
        writeCheckpoints_->setVisible(restartUi);
    setFormRowVisible(advForm_, checkpointInterval_, restartUi);
    setFormRowVisible(advForm_, restartStep_, restartUi);
    if (pickCheckpointBtn_)
        pickCheckpointBtn_->setVisible(restartUi);
    if (restartHint_)
        restartHint_->setVisible(restartUi);
}

void ParamPanel::applyModeDefaults(bool stirring) {
    // Block signals so switching examples does not spam parametersChanged mid-load.
    const QSignalBlocker b1(dpMm_);
    const QSignalBlocker b2(endTime_);
    const QSignalBlocker b3(stateInterval_);
    const QSignalBlocker b4(relaxSteps_);
    const QSignalBlocker b5(relaxVtpEvery_);
    const QSignalBlocker b6(powerKw_);
    const QSignalBlocker b7(heatMode_);
    const QSignalBlocker b8(meltHeightMm_);
    const QSignalBlocker b9(crucibleDiamMm_);

    meltHeightMm_->setValue(stirring ? 230.0 : 230.0); // Doc248 H230
    crucibleDiamMm_->setValue(283.0);
    t0K_->setValue(1273.15);
    device_->setCurrentIndex(device_->findData(QStringLiteral("cpu")));
    if (hSide_)
        hSide_->setValue(70.0);
    if (hBottom_)
        hBottom_->setValue(35.0);
    if (hFree_)
        hFree_->setValue(10.0);
    if (emissivity_)
        emissivity_->setValue(0.4);

    if (stirring) {
        dpMm_->setValue(4.0); // 0.004 m — match Linux mechanical-stirring
        endTime_->setValue(0.6);
        stateInterval_->setValue(0.05);
        relaxSteps_->setValue(50);
        relaxVtpEvery_->setValue(25);
        heatMode_->setCurrentIndex(heatMode_->findData(QStringLiteral("em_frozen_q")));
        powerKw_->setValue(30.0); // melt absorbed power target (kW)
        rpm_->setValue(10.0);
        spinDir_->setCurrentIndex(spinDir_->findData(QStringLiteral("cw")));
        omegaRamp_->setValue(0.005);
        c0_->setValue(8.0);
        clampTop_->setValue(0.05);
        maxWallHours_->setValue(0.5);
        paddleEGPa_->setValue(200.0); // rigid product default; elastic soft-E is advanced
        paddleRho_->setValue(7900.0);
        paddlePoisson_->setValue(0.30);
        paddleZMinMm_->setValue(20.0);
        sigma_->setValue(16.0);
        muPaS_->setValue(14.532);
        hydroSettle_->setValue(0.01);
        if (paddleElasticBox_)
            paddleElasticBox_->setCurrentIndex(paddleElasticBox_->findData(QStringLiteral("rigid")));
        if (paddleConstitutive_)
            paddleConstitutive_->setCurrentIndex(paddleConstitutive_->findData(QStringLiteral("neo_hookean")));
    } else {
        // Client NC factory: GPT+EM engineering window (Linux f5bacf795)
        dpMm_->setValue(10.0); // 0.010 m
        endTime_->setValue(10.0);
        stateInterval_->setValue(1.0);
        relaxSteps_->setValue(1000);
        relaxVtpEvery_->setValue(200);
        heatMode_->setCurrentIndex(heatMode_->findData(QStringLiteral("em_frozen_q")));
        powerKw_->setValue(18.0); // ASSUMED absorbed; generator ledger 30 kW
        sigma_->setValue(16.0);
        muPaS_->setValue(14.532);
        hydroSettle_->setValue(1.0);
        rpm_->setValue(10.0);
        paddleZMinMm_->setValue(20.0);
        paddleEGPa_->setValue(200.0);
        paddleRho_->setValue(7900.0);
        paddlePoisson_->setValue(0.30);
        omegaRamp_->setValue(0.005);
        c0_->setValue(8.0);
        clampTop_->setValue(0.05);
        maxWallHours_->setValue(0.5);
        if (buoyancyModel_)
            buoyancyModel_->setCurrentIndex(buoyancyModel_->findData(QStringLiteral("boussinesq")));
    }
    syncHeatWidgets();
}

void ParamPanel::setStirringMode(bool stirring, bool applyDefaults) {
    stirring_ = stirring;
    if (applyDefaults)
        applyModeDefaults(stirring);
    syncModeVisibility();
    updatePaddleHeightHint();
    refreshModeHint();
}

void ParamPanel::refreshModeHint() {
    if (!modeHint_)
        return;
    if (stirring_) {
        modeHint_->setText(paddleIsElastic()
                               ? QString::fromUtf8("仿真参数 — 机械搅拌 / 弹性桨（F0/F1）")
                               : QString::fromUtf8("仿真参数 — 机械搅拌 / 刚体桨（产品默认）"));
    } else {
        modeHint_->setText(QString::fromUtf8("仿真参数 — 自然对流（交付默认：电磁加热 / 冻结空间 Q）"));
    }
    syncHeatWidgets();
}

void ParamPanel::syncGeometryWidgets() {
    const bool parametric = crucibleGeometryMode() == QLatin1String("parametric_cylinder");
    if (crucibleDiamMm_)
        crucibleDiamMm_->setEnabled(parametric || true); // diameter always editable; STL 仅展示时仍可改目标内径
    Q_UNUSED(parametric);
}

void ParamPanel::updatePaddleHeightHint() {
    if (!paddleHeightHint_)
        return;
    if (!stirring_) {
        paddleHeightHint_->setText(QString::fromUtf8("自然对流工况不使用搅拌桨高度。"));
        paddleHeightHint_->setStyleSheet("color:#555;");
        return;
    }
    const QString warn = paddleHeightWarning();
    const double botMm = crucibleInnerBottomMeters() * 1000.0;
    const double topMm = crucibleTopMeters() * 1000.0;
    if (warn.isEmpty()) {
        paddleHeightHint_->setText(
            QString::fromUtf8("允许范围：高于坩埚底 %1 mm，低于液面顶 %2 mm（轴偏心 x=%3 mm 固定）。")
                .arg(botMm, 0, 'f', 1)
                .arg(topMm, 0, 'f', 1)
                .arg(kAxisXPaddleM * 1000.0, 0, 'f', 1));
        paddleHeightHint_->setStyleSheet("color:#1f7a1f;");
    } else {
        paddleHeightHint_->setText(warn);
        paddleHeightHint_->setStyleSheet("color:#b00020; font-weight:600;");
    }
}

double ParamPanel::particleSpacing() const {
    return dpMm_ ? dpMm_->value() * 0.001 : 0.005;
}

double ParamPanel::displayGaussianRadius() const {
    return particleSpacing() * 0.5;
}

QString ParamPanel::syclDevice() const {
    return device_ ? device_->currentData().toString() : QStringLiteral("cpu");
}

void ParamPanel::setSyclDevice(const QString &device) {
    if (!device_)
        return;
    const QString d = (device == QLatin1String("gpu") || device == QLatin1String("nvidia_sycl_gpu"))
                          ? QStringLiteral("gpu")
                          : QStringLiteral("cpu");
    const int idx = device_->findData(d);
    if (idx >= 0 && device_->currentIndex() != idx) {
        const QSignalBlocker b(device_);
        device_->setCurrentIndex(idx);
    }
}

double ParamPanel::endTimeSeconds() const {
    return endTime_ ? endTime_->value() : 0.0;
}

QString ParamPanel::heatingMode() const {
    return heatMode_ ? heatMode_->currentData().toString() : QStringLiteral("smoke_zero_q");
}

bool ParamPanel::heatingEnabled() const {
    const QString m = heatingMode();
    return m == QLatin1String("em_frozen_q") || m == QLatin1String("uniform_heat") ||
           m == QLatin1String("prescribed_power"); // legacy case.json
}

double ParamPanel::absorbedPowerWatts() const {
    return powerKw_ ? powerKw_->value() * 1000.0 : 0.0;
}

QString ParamPanel::buoyancyModel() const {
    return buoyancyModel_ ? buoyancyModel_->currentData().toString() : QStringLiteral("boussinesq");
}

bool ParamPanel::paddleIsElastic() const {
    if (!paddleElasticBox_)
        return false;
    return paddleElasticBox_->currentData().toString() == QLatin1String("elastic");
}

QString ParamPanel::paddleConstitutive() const {
    return paddleConstitutive_ ? paddleConstitutive_->currentData().toString()
                               : QStringLiteral("neo_hookean");
}

bool ParamPanel::writeCheckpoints() const {
    return writeCheckpoints_ && writeCheckpoints_->isChecked();
}

double ParamPanel::checkpointIntervalSeconds() const {
    return checkpointInterval_ ? checkpointInterval_->value() : 2.0;
}

int ParamPanel::restartStep() const {
    return restartStep_ ? restartStep_->value() : 0;
}

void ParamPanel::setRestartStep(int step) {
    if (restartStep_)
        restartStep_->setValue(qMax(0, step));
}

double ParamPanel::meltHeightMeters() const {
    return meltHeightMm_ ? meltHeightMm_->value() * 0.001 : 0.180;
}

double ParamPanel::crucibleDiameterMeters() const {
    return crucibleDiamMm_ ? crucibleDiamMm_->value() * 0.001 : 0.283;
}

double ParamPanel::crucibleInnerBottomMeters() const {
    return kInnerBottomM;
}

double ParamPanel::crucibleTopMeters() const {
    return kInnerBottomM + meltHeightMeters();
}

double ParamPanel::paddleZMinMeters() const {
    return paddleZMinMm_ ? paddleZMinMm_->value() * 0.001 : 0.020;
}

double ParamPanel::sigmaSiemensPerMeter() const {
    return sigma_ ? sigma_->value() : 16.0;
}

double ParamPanel::viscosityPaS() const {
    return muPaS_ ? muPaS_->value() : 14.532;
}

double ParamPanel::paddleYoungsModulusPa() const {
    return paddleEGPa_ ? paddleEGPa_->value() * 1.0e9 : 2.0e11;
}

double ParamPanel::paddleDensityKgM3() const {
    return paddleRho_ ? paddleRho_->value() : 7900.0;
}

double ParamPanel::paddlePoisson() const {
    return paddlePoisson_ ? paddlePoisson_->value() : 0.30;
}

QString ParamPanel::crucibleGeometryMode() const {
    return crucibleGeomMode_ ? crucibleGeomMode_->currentData().toString() : QStringLiteral("stl_display");
}

QString ParamPanel::paddleHeightWarning() const {
    if (!stirring_)
        return {};
    const double z = paddleZMinMeters();
    const double bot = crucibleInnerBottomMeters();
    const double top = crucibleTopMeters();
    if (z <= bot + 1.0e-6)
        return QString::fromUtf8("搅拌桨最低点不能低于或等于坩埚底部（底 z=%1 mm）。")
            .arg(bot * 1000.0, 0, 'f', 1);
    if (z >= top - 1.0e-6)
        return QString::fromUtf8("搅拌桨最低点不能高于或等于坩埚液面顶部（顶 z=%1 mm）。")
            .arg(top * 1000.0, 0, 'f', 1);
    return {};
}

QStringList ParamPanel::validateGeometry() const {
    QStringList out;
    const QString paddleWarn = paddleHeightWarning();
    if (!paddleWarn.isEmpty())
        out << paddleWarn;
    if (crucibleDiameterMeters() <= 0.01)
        out << QString::fromUtf8("坩埚内径过小");
    if (meltHeightMeters() <= 0.01)
        out << QString::fromUtf8("液位过小");
    return out;
}

void ParamPanel::syncHeatWidgets() {
    if (powerKw_)
        powerKw_->setEnabled(heatingEnabled());
    if (heatingEnabled() && endTime_ && stirring_ && endTime_->value() < 0.2)
        endTime_->setValue(0.2);
    if (heatingEnabled() && endTime_ && !stirring_ && endTime_->value() < 0.05)
        endTime_->setValue(0.05);
    if (heatNote_) {
        const QString mode = heatingMode();
        if (!heatingEnabled()) {
            heatNote_->setText(QString::fromUtf8("对照路径：无焦耳热。交付验收请改回「电磁加热」。"));
        } else if (mode == QLatin1String("uniform_heat")) {
            if (stirring_) {
                heatNote_->setText(QString::fromUtf8(
                    "均匀体积热：熔体吸收功率均分到熔体体积（开发/对照路径）。"
                    "交付主路径请选「电磁加热」。"));
            } else {
                heatNote_->setText(QString::fromUtf8(
                    "自然对流暂未接均匀体积热求解器路径；当前仍走电磁冻结空间 Q。"
                    "需要均匀热请用机械搅拌工况。"));
            }
        } else if (stirring_) {
            heatNote_->setText(QString::fromUtf8(
                "搅拌电磁加热：先在熔体粒子上求解感应焦耳热并按吸收功率标定，"
                "再冻结空间 Q 进入加热弹性 FSI（F1 --heat-mode=em-frozen-q）。"));
        } else {
            heatNote_->setText(QString::fromUtf8(
                "自然对流交付：先求解感应焦耳热并按熔体吸收功率标定，"
                "再冻结空间 Q 分布进入热扩散与流动（--spatial-frozen-q）。"));
        }
    }
}

QStringList ParamPanel::removeFlag(QStringList args, const QString &key) {
    const QString prefix = key.endsWith('=') ? key : (key + "=");
    QStringList out;
    out.reserve(args.size());
    for (const auto &a : args) {
        if (a.startsWith(prefix) || a == key)
            continue;
        out << a;
    }
    return out;
}

QStringList ParamPanel::removeBareFlag(QStringList args, const QString &flag) {
    QStringList out;
    out.reserve(args.size());
    for (const auto &a : args) {
        if (a == flag)
            continue;
        out << a;
    }
    return out;
}

QStringList ParamPanel::upsertFlag(QStringList args, const QString &key, const QString &value) {
    const QString prefix = key.endsWith('=') ? key : (key + "=");
    for (int i = 0; i < args.size(); ++i) {
        if (args[i].startsWith(prefix) || args[i] == key) {
            args[i] = prefix + value;
            return args;
        }
    }
    args << (prefix + value);
    return args;
}

QStringList ParamPanel::upsertFlag(QStringList args, const QString &key, double value, int prec) {
    return upsertFlag(args, key, QString::number(value, 'g', prec));
}

QStringList ParamPanel::upsertFlag(QStringList args, const QString &key, int value) {
    return upsertFlag(args, key, QString::number(value));
}

double ParamPanel::parseFlag(const QStringList &args, const QString &key, double fallback) {
    const QString prefix = key.endsWith('=') ? key : (key + "=");
    for (const auto &a : args) {
        if (a.startsWith(prefix)) {
            bool ok = false;
            const double v = a.mid(prefix.size()).toDouble(&ok);
            if (ok)
                return v;
        }
    }
    return fallback;
}

int ParamPanel::parseFlagInt(const QStringList &args, const QString &key, int fallback) {
    const QString prefix = key.endsWith('=') ? key : (key + "=");
    for (const auto &a : args) {
        if (a.startsWith(prefix)) {
            bool ok = false;
            const int v = a.mid(prefix.size()).toInt(&ok);
            if (ok)
                return v;
        }
    }
    return fallback;
}

void ParamPanel::loadFromProject(const CaseProject &project) {
    // 1) Reset to the selected mode's defaults so NC ↔ stirring never keeps the other mode's leftovers.
    setStirringMode(project.stirringEnabled, true);

    // 2) Overlay values from this case.json / smoke args (mode-specific).
    const auto &relax = project.relaxArgs;
    const auto &run = project.runArgs;
    const auto ui = project.raw.value("ui").toObject();
    const auto geom = project.raw.value("geometry").toObject();
    const auto heating = project.raw.value("heating").toObject();
    const auto thermal = project.raw.value("thermal").toObject();
    const auto numerics = project.raw.value("numerics").toObject();
    const auto runObjEarly = project.raw.value("run").toObject();

    const double dpDefault = project.stirringEnabled ? 0.004 : 0.010;
    const double dp = numerics.value("dp_m").toDouble(
        geom.value("dp_m").toDouble(parseFlag(relax, "--dp", parseFlag(run, "--dp", dpDefault))));
    dpMm_->setValue(dp * 1000.0);
    const double meltH = geom.value("melt_height_m").toDouble(
        parseFlag(relax, "--melt-height", parseFlag(run, "--melt-height", 0.23)));
    meltHeightMm_->setValue(meltH * 1000.0);
    endTime_->setValue(runObjEarly.value("end_time_s").toDouble(
        parseFlag(run, "--end-time", project.stirringEnabled ? 0.6 : 10.0)));
    stateInterval_->setValue(runObjEarly.value("output_interval_s").toDouble(parseFlag(
        run, "--state-record-interval", project.stirringEnabled ? 0.05 : 1.0)));
    relaxSteps_->setValue(numerics.value("relax_steps").toInt(
        parseFlagInt(relax, "--relax-steps", project.stirringEnabled ? 50 : 1000)));
    relaxVtpEvery_->setValue(numerics.value("relax_vtp_every").toInt(
        parseFlagInt(relax, "--relax-vtp-every", project.stirringEnabled ? 25 : 200)));

    const double meltR = geom.value("crucible_inner_diameter_m").toDouble(
                             parseFlag(relax, "--melt-radius", parseFlag(run, "--melt-radius", 0.1415)) * 2.0) *
                         0.5;
    crucibleDiamMm_->setValue(geom.value("crucible_inner_diameter_m").toDouble(meltR * 2.0) * 1000.0);
    if (ui.contains("crucible_diameter_mm"))
        crucibleDiamMm_->setValue(ui.value("crucible_diameter_mm").toDouble(283.0));

    t0K_->setValue(thermal.value("t_initial_k").toDouble(ui.value("initial_temperature_K").toDouble(1273.15)));
    const double absorbW = heating.value("target_absorbed_power_W").toDouble(
        heating.value("melt_absorbed_power_W").toDouble(-1.0));
    if (absorbW >= 0.0)
        powerKw_->setValue(absorbW / 1000.0);
    else if (ui.contains("absorbed_power_kW"))
        powerKw_->setValue(ui.value("absorbed_power_kW").toDouble(project.stirringEnabled ? 30.0 : 18.0));
    if (hSide_)
        hSide_->setValue(thermal.value("h_side_W_m2K").toDouble(parseFlag(run, "--h-side", 70.0)));
    if (hBottom_)
        hBottom_->setValue(thermal.value("h_bottom_W_m2K").toDouble(parseFlag(run, "--h-bottom", 35.0)));
    if (hFree_)
        hFree_->setValue(thermal.value("h_free_W_m2K").toDouble(parseFlag(run, "--h-free", 10.0)));
    if (emissivity_)
        emissivity_->setValue(thermal.value("emissivity").toDouble(parseFlag(run, "--emissivity", 0.4)));
    QString heatModeKey = ui.value("heating_mode").toString("em_frozen_q");
    const QString heatCaseMode = heating.value("mode").toString();
    if (heatCaseMode == QLatin1String("none") || heatCaseMode == QLatin1String("smoke_zero_q"))
        heatModeKey = QStringLiteral("smoke_zero_q");
    else if (heatCaseMode == QLatin1String("uniform_heat") || heatCaseMode == QLatin1String("assumed_volumetric"))
        heatModeKey = project.stirringEnabled ? QStringLiteral("em_frozen_q") : QStringLiteral("uniform_heat");
    else if (heatCaseMode == QLatin1String("fixed_absorbed_power") ||
             heatCaseMode == QLatin1String("spatial_frozen_q"))
        heatModeKey = QStringLiteral("em_frozen_q");
    if (heatModeKey == QLatin1String("prescribed_power"))
        heatModeKey = QStringLiteral("em_frozen_q"); // legacy → delivery EM path
    const int heatIdx = heatMode_->findData(heatModeKey);
    if (heatIdx >= 0)
        heatMode_->setCurrentIndex(heatIdx);

    if (project.stirringEnabled) {
        const auto stirring = project.raw.value("stirring").toObject();
        rpm_->setValue(stirring.value("rpm").toDouble(10.0));
        const int dirIdx = spinDir_->findData(ui.value("spin_direction").toString("cw"));
        spinDir_->setCurrentIndex(dirIdx >= 0 ? dirIdx : 0);
        omegaRamp_->setValue(parseFlag(run, "--omega-ramp", 0.005));
        c0_->setValue(parseFlag(run, "--c0", 8.0));
        clampTop_->setValue(parseFlag(run, "--clamp-top-band", 0.05));
        maxWallHours_->setValue(parseFlag(run, "--max-wall-hours", 0.5));
        paddleEGPa_->setValue(ui.value("paddle_E_GPa").toDouble(parseFlag(run, "--youngs-modulus", 2.0e11) / 1.0e9));
        paddleRho_->setValue(ui.value("paddle_rho_kg_m3").toDouble(parseFlag(run, "--solid-rho", 7900.0)));
        paddlePoisson_->setValue(ui.value("paddle_poisson").toDouble(parseFlag(run, "--poisson", 0.30)));
        paddleZMinMm_->setValue(
            ui.value("paddle_z_min_mm").toDouble(parseFlag(run, "--paddle-z-min", 0.020) * 1000.0));

        QString paddleMode = stirring.value("paddle_mode").toString();
        if (paddleMode.isEmpty()) {
            const QString mech = project.raw.value("mechanics_mode").toString(project.mechanicsMode);
            paddleMode = (mech == QLatin1String("elastic_driven") || mech == QLatin1String("elastic"))
                             ? QStringLiteral("elastic")
                             : QStringLiteral("rigid");
        }
        if (paddleMode == QLatin1String("elastic_driven"))
            paddleMode = QStringLiteral("elastic");
        if (paddleElasticBox_) {
            const int i = paddleElasticBox_->findData(paddleMode == QLatin1String("elastic")
                                                          ? QStringLiteral("elastic")
                                                          : QStringLiteral("rigid"));
            paddleElasticBox_->setCurrentIndex(i >= 0 ? i : 0);
        }
        QString constitutive = stirring.value("paddle_constitutive").toString("neo_hookean");
        for (const auto &a : run) {
            if (a.startsWith(QLatin1String("--paddle-constitutive=")))
                constitutive = a.mid(QStringLiteral("--paddle-constitutive=").size());
        }
        if (paddleConstitutive_) {
            const int i = paddleConstitutive_->findData(constitutive);
            paddleConstitutive_->setCurrentIndex(i >= 0 ? i : 0);
        }
    } else {
        const auto material = project.raw.value("material").toObject();
        sigma_->setValue(material.value("sigma_S_per_m_at_ref").toDouble(
            ui.value("sigma_S_per_m").toDouble(parseFlag(run, "--sigma", 16.0))));
        muPaS_->setValue(material.value("mu_Pa_s_at_ref").toDouble(
            ui.value("mu_Pa_s").toDouble(parseFlag(run, "--mu", 14.532))));
        hydroSettle_->setValue(runObjEarly.value("hydro_settle_s").toDouble(
            parseFlag(run, "--hydro-settle-time", 1.0)));
        QString buoy = project.raw.value("material").toObject().value("buoyancy_model").toString("boussinesq");
        for (const auto &a : run) {
            if (a.startsWith(QLatin1String("--buoyancy-model=")))
                buoy = a.mid(QStringLiteral("--buoyancy-model=").size());
            if (a == QLatin1String("--zero-buoyancy") || a == QLatin1String("--no-boussinesq"))
                buoy = QStringLiteral("none");
        }
        if (buoyancyModel_) {
            const int i = buoyancyModel_->findData(buoy);
            buoyancyModel_->setCurrentIndex(i >= 0 ? i : 0);
        }
    }

    const int geomIdx = crucibleGeomMode_->findData(ui.value("crucible_geometry_mode").toString("stl_display"));
    crucibleGeomMode_->setCurrentIndex(geomIdx >= 0 ? geomIdx : 0);

    const QString dev = project.raw.value("backend").toObject().value("sycl_device").toString("cpu");
    const int didx = device_->findData(dev);
    device_->setCurrentIndex(didx >= 0 ? didx : 0);

    const auto runObj = project.raw.value("run").toObject();
    if (writeCheckpoints_)
        writeCheckpoints_->setChecked(runObj.value("write_checkpoints").toBool(true));
    if (checkpointInterval_)
        checkpointInterval_->setValue(runObj.value("checkpoint_interval_s").toDouble(2.0));
    if (restartStep_)
        restartStep_->setValue(runObj.value("restart_step").toInt(0));

    syncHeatWidgets();
    syncGeometryWidgets();
    syncModeVisibility();
    updatePaddleHeightHint();
    refreshModeHint();
    emit particleSpacingChanged(particleSpacing());
}

QStringList ParamPanel::buildRelaxArgs(const QStringList &baseArgs, const QString &bodiesCsv) const {
    QStringList args = baseArgs;
    args = upsertFlag(args, "--dp", particleSpacing());
    args = upsertFlag(args, "--relax-steps", relaxSteps_->value());
    args = upsertFlag(args, "--relax-vtp-every", relaxVtpEvery_->value());
    args = upsertFlag(args, "--melt-height", meltHeightMeters());
    args = upsertFlag(args, "--melt-radius", crucibleDiameterMeters() * 0.5);
    if (stirring_) {
        const QString bodies = bodiesCsv.isEmpty() ? QStringLiteral("all") : bodiesCsv;
        args = upsertFlag(args, "--bodies", bodies);
        args = upsertFlag(args, "--paddle-z-min", paddleZMinMeters());
    }
    return args;
}

QStringList ParamPanel::buildRunArgs(const QStringList &baseArgs) const {
    QStringList args = baseArgs;
    args = upsertFlag(args, "--end-time", endTime_->value());
    if (stateInterval_->value() > 0.0)
        args = upsertFlag(args, "--state-record-interval", stateInterval_->value());

    if (stirring_) {
        // Stirring CLIs do not accept NC material/geometry / buoyancy flags.
        args = removeFlag(args, "--sigma");
        args = removeFlag(args, "--mu");
        args = removeFlag(args, "--melt-height");
        args = removeFlag(args, "--melt-radius");
        args = removeFlag(args, "--dp");
        args = removeFlag(args, "--target-power");
        args = removeFlag(args, "--em-control");
        args = removeFlag(args, "--buoyancy-model");
        args = removeBareFlag(args, "--spatial-frozen-q");
        args = removeBareFlag(args, "--enable-thermal-diffusion");
        args = removeBareFlag(args, "--zero-q");
        args = removeBareFlag(args, "--zero-buoyancy");
        args = removeBareFlag(args, "--no-boussinesq");
        args = removeBareFlag(args, "--no-thermal-diffusion");

        args = upsertFlag(args, "--omega-ramp", omegaRamp_->value());
        args = upsertFlag(args, "--c0", c0_->value());
        args = upsertFlag(args, "--clamp-top-band", clampTop_->value());
        args = upsertFlag(args, "--max-wall-hours", maxWallHours_->value());
        args = upsertFlag(args, "--paddle-z-min", paddleZMinMeters());
        args = removeFlag(args, "--heat-mode");
        args = removeBareFlag(args, "--em-frozen-q");
        args = removeBareFlag(args, "--uniform-heat");

        const bool elastic = paddleIsElastic();
        if (elastic) {
            if (rpm_)
                args = upsertFlag(args, "--rpm", rpm_->value());
            args = upsertFlag(args, "--youngs-modulus", paddleYoungsModulusPa());
            args = upsertFlag(args, "--solid-rho", paddleDensityKgM3());
            args = upsertFlag(args, "--poisson", paddlePoisson());
            args = upsertFlag(args, "--paddle-constitutive", paddleConstitutive());
            if (heatingEnabled()) {
                args = removeBareFlag(args, "--zero-q");
                args = upsertFlag(args, "--heat-power", absorbedPowerWatts());
                const QString mode = heatingMode();
                if (mode == QLatin1String("uniform_heat"))
                    args = upsertFlag(args, "--heat-mode", QStringLiteral("uniform"));
                else
                    args = upsertFlag(args, "--heat-mode", QStringLiteral("em-frozen-q"));
                args = upsertFlag(args, "--screen-every", 1);
                args = upsertFlag(args, "--csv-every", 1);
                if (endTime_->value() < 0.05) {
                    if (!args.contains(QLatin1String("--allow-short-heat")))
                        args << QStringLiteral("--allow-short-heat");
                } else {
                    args = removeBareFlag(args, "--allow-short-heat");
                }
            } else {
                args = removeFlag(args, "--heat-power");
                args = removeFlag(args, "--heat-mode");
                args = removeBareFlag(args, "--allow-short-heat");
            }
            // Elastic F0/F1: no RestartIO yet
            args = removeBareFlag(args, "--write-checkpoints");
            args = removeFlag(args, "--checkpoint-interval");
            args = removeFlag(args, "--restart-step");
        } else {
            // Rigid paddle binary: prescribed heat required; no E/ρ/ν / heat-mode / rpm CLI.
            args = removeFlag(args, "--rpm");
            args = removeFlag(args, "--youngs-modulus");
            args = removeFlag(args, "--solid-rho");
            args = removeFlag(args, "--poisson");
            args = removeFlag(args, "--paddle-constitutive");
            args = removeFlag(args, "--heat-mode");
            args = removeBareFlag(args, "--allow-short-heat");
            args = removeBareFlag(args, "--zero-q");
            args = upsertFlag(args, "--heat-power", qMax(absorbedPowerWatts(), 1.0));
            args = upsertFlag(args, "--screen-every", 1);
            args = upsertFlag(args, "--csv-every", 1);
            // Rigid has RestartIO
            args = removeBareFlag(args, "--write-checkpoints");
            args = removeFlag(args, "--checkpoint-interval");
            args = removeFlag(args, "--restart-step");
            if (writeCheckpoints() || checkpointIntervalSeconds() > 0.0) {
                if (!args.contains(QLatin1String("--write-checkpoints")))
                    args << QStringLiteral("--write-checkpoints");
                args = upsertFlag(args, "--checkpoint-interval", checkpointIntervalSeconds());
            }
            if (restartStep() > 0)
                args = upsertFlag(args, "--restart-step", restartStep());
        }
    } else {
        args = upsertFlag(args, "--sigma", sigmaSiemensPerMeter());
        args = upsertFlag(args, "--mu", viscosityPaS());
        args = upsertFlag(args, "--melt-height", meltHeightMeters());
        args = upsertFlag(args, "--melt-radius", crucibleDiameterMeters() * 0.5);
        args = upsertFlag(args, "--dp", particleSpacing());
        args = upsertFlag(args, "--hydro-settle-time", hydroSettle_->value());
        args = removeFlag(args, "--paddle-constitutive");
        args = removeBareFlag(args, "--zero-buoyancy");
        args = removeBareFlag(args, "--no-boussinesq");
        args = upsertFlag(args, "--buoyancy-model", buoyancyModel());
        args = upsertFlag(args, "--thermal-bc", QStringLiteral("french-natural"));
        if (hSide_)
            args = upsertFlag(args, "--h-side", hSide_->value());
        if (hBottom_)
            args = upsertFlag(args, "--h-bottom", hBottom_->value());
        if (hFree_)
            args = upsertFlag(args, "--h-free", hFree_->value());
        if (emissivity_)
            args = upsertFlag(args, "--emissivity", emissivity_->value(), 3);
        // GPT init-T CSV requires paper-flat slip top (solver exit=2 otherwise).
        bool hasInitT = false;
        for (const auto &a : args) {
            if (a.startsWith(QLatin1String("--init-T-rz-csv=")))
                hasInitT = true;
        }
        if (hasInitT && !args.contains(QLatin1String("--doc223-paper-flat-slip-top")))
            args << QStringLiteral("--doc223-paper-flat-slip-top");
        if (heatingEnabled()) {
            args = removeBareFlag(args, "--zero-q");
            args = removeBareFlag(args, "--no-thermal-diffusion");
            args = removeFlag(args, "--target-power");
            args = upsertFlag(args, "--target-power", absorbedPowerWatts());
            args = upsertFlag(args, "--em-control", QStringLiteral("fixed-power"));
            if (!args.contains(QLatin1String("--enable-thermal-diffusion")))
                args << QStringLiteral("--enable-thermal-diffusion");
            if (!args.contains(QLatin1String("--spatial-frozen-q")))
                args << QStringLiteral("--spatial-frozen-q");
        } else {
            args = removeFlag(args, "--target-power");
            args = removeFlag(args, "--heat-power");
            args = removeBareFlag(args, "--enable-thermal-diffusion");
            args = removeFlag(args, "--em-control");
            if (!args.contains(QLatin1String("--zero-q")))
                args << QStringLiteral("--zero-q");
        }
        // NC RestartIO: always allow write-checkpoints even when heating mode=none (Linux fix).
        args = removeBareFlag(args, "--write-checkpoints");
        args = removeFlag(args, "--checkpoint-interval");
        args = removeFlag(args, "--restart-step");
        if (writeCheckpoints() || checkpointIntervalSeconds() > 0.0) {
            if (!args.contains(QLatin1String("--write-checkpoints")))
                args << QStringLiteral("--write-checkpoints");
            args = upsertFlag(args, "--checkpoint-interval", checkpointIntervalSeconds());
        }
        if (restartStep() > 0)
            args = upsertFlag(args, "--restart-step", restartStep());
    }
    return args;
}

void ParamPanel::applyToProject(CaseProject &project) const {
    project.relaxArgs = buildRelaxArgs(project.relaxArgs);
    project.runArgs = buildRunArgs(project.runArgs);

    QJsonObject raw = project.raw;
    QJsonObject stirring = raw.value("stirring").toObject();
    stirring.insert("enabled", stirring_);
    if (stirring_) {
        stirring.insert("rpm", rpm_->value());
        const bool elastic = paddleIsElastic();
        stirring.insert("paddle_mode", elastic ? QStringLiteral("elastic") : QStringLiteral("rigid"));
        stirring.insert("mechanics_mode", elastic ? QStringLiteral("elastic_driven")
                                                 : QStringLiteral("prescribed_rigid_rotation"));
        stirring.insert("paddle_constitutive", paddleConstitutive());
        raw.insert("mechanics_mode", elastic ? QStringLiteral("elastic_driven")
                                             : QStringLiteral("prescribed_rigid_rotation"));
        project.mechanicsMode = elastic ? QStringLiteral("elastic_driven")
                                        : QStringLiteral("prescribed_rigid_rotation");
    }
    raw.insert("stirring", stirring);

    QJsonObject material = raw.value("material").toObject();
    if (!stirring_)
        material.insert("buoyancy_model", buoyancyModel());
    raw.insert("material", material);

    QJsonObject backend = raw.value("backend").toObject();
    backend.insert("sycl_device", device_->currentData().toString());
    QJsonObject env = backend.value("env").toObject();
    env.insert("SPHINXSYS_SYCL_DEVICE", device_->currentData().toString());
    backend.insert("env", env);
    raw.insert("backend", backend);

    QJsonObject ui = raw.value("ui").toObject();
    ui.insert("initial_temperature_K", t0K_->value());
    ui.insert("absorbed_power_kW", powerKw_->value());
    ui.insert("heating_mode", heatMode_->currentData().toString());
    ui.insert("spin_direction", spinDir_->currentData().toString());
    ui.insert("melt_height_mm", meltHeightMm_->value());
    ui.insert("particle_spacing_mm", dpMm_->value());
    ui.insert("sigma_S_per_m", sigmaSiemensPerMeter());
    ui.insert("mu_Pa_s", viscosityPaS());
    ui.insert("buoyancy_model", buoyancyModel());
    ui.insert("paddle_mode", paddleIsElastic() ? QStringLiteral("elastic") : QStringLiteral("rigid"));
    ui.insert("paddle_constitutive", paddleConstitutive());
    ui.insert("paddle_E_GPa", paddleEGPa_ ? paddleEGPa_->value() : 200.0);
    ui.insert("paddle_rho_kg_m3", paddleDensityKgM3());
    ui.insert("paddle_poisson", paddlePoisson());
    ui.insert("paddle_z_min_mm", paddleZMinMm_ ? paddleZMinMm_->value() : 20.0);
    ui.insert("crucible_diameter_mm", crucibleDiamMm_ ? crucibleDiamMm_->value() : 283.0);
    ui.insert("crucible_geometry_mode", crucibleGeometryMode());
    ui.insert("crucible_center_fixed", QStringLiteral("0,0"));
    ui.insert("crucible_axis_fixed", QStringLiteral("+Z"));
    ui.insert("crucible_inner_bottom_mm", kInnerBottomM * 1000.0);
    ui.insert("paddle_axis_x_mm", kAxisXPaddleM * 1000.0);
    raw.insert("ui", ui);

    QJsonObject geomOut = raw.value("geometry").toObject();
    geomOut.insert("melt_height_m", meltHeightMeters());
    geomOut.insert("crucible_inner_diameter_m", crucibleDiameterMeters());
    geomOut.insert("dp_m", particleSpacing());
    raw.insert("geometry", geomOut);

    QJsonObject heatingOut = raw.value("heating").toObject();
    heatingOut.insert("target_absorbed_power_W", absorbedPowerWatts());
    heatingOut.insert("melt_absorbed_power_W", absorbedPowerWatts());
    heatingOut.insert("heat_power_W", absorbedPowerWatts());
    if (!stirring_)
        heatingOut.insert("mode", heatingEnabled() ? QStringLiteral("fixed_absorbed_power")
                                                   : QStringLiteral("none"));
    raw.insert("heating", heatingOut);

    QJsonObject thermalOut = raw.value("thermal").toObject();
    thermalOut.insert("boundary_mode", QStringLiteral("french_natural"));
    if (hSide_)
        thermalOut.insert("h_side_W_m2K", hSide_->value());
    if (hBottom_)
        thermalOut.insert("h_bottom_W_m2K", hBottom_->value());
    if (hFree_)
        thermalOut.insert("h_free_W_m2K", hFree_->value());
    if (emissivity_)
        thermalOut.insert("emissivity", emissivity_->value());
    thermalOut.insert("t_initial_k", t0K_->value());
    raw.insert("thermal", thermalOut);

    QJsonObject run = raw.value("run").toObject();
    run.insert("end_time_s", endTime_->value());
    run.insert("output_interval_s", stateInterval_->value());
    run.insert("hydro_settle_s", hydroSettle_ ? hydroSettle_->value() : 0.0);
    run.insert("write_checkpoints", writeCheckpoints());
    run.insert("checkpoint_interval_s", checkpointIntervalSeconds());
    run.insert("restart_step", restartStep());
    raw.insert("run", run);

    QJsonObject solver = raw.value("solver").toObject();
    QJsonObject smoke = solver.value("smoke").toObject();
    QJsonArray relaxArr;
    for (const auto &a : project.relaxArgs)
        relaxArr.append(a);
    QJsonArray runArr;
    for (const auto &a : project.runArgs)
        runArr.append(a);
    smoke.insert("relax_args", relaxArr);
    smoke.insert("run_args", runArr);
    solver.insert("smoke", smoke);
    raw.insert("solver", solver);
    project.raw = raw;
}
