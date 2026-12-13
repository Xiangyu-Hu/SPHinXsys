#include "MainWindow.h"
#include "MonitorPlotWidget.h"
#include "ParamPanel.h"
#include "SecondaryDevDialog.h"
#include "VtkViewWidget.h"

#include <algorithm>

#include <QCheckBox>
#include <QComboBox>
#include <QCoreApplication>
#include <QDateTime>
#include <QDesktopServices>
#include <QDialog>
#include <QDialogButtonBox>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QFileDialog>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLabel>
#include <QListWidget>
#include <QListWidgetItem>
#include <QMap>
#include <QMessageBox>
#include <QPair>
#include <QSignalBlocker>
#include <QPlainTextEdit>
#include <QProcess>
#include <QProcessEnvironment>
#include <QPushButton>
#include <QRegularExpression>
#include <QSet>
#include <QSettings>
#include <QSlider>
#include <QSplitter>
#include <QStackedWidget>
#include <QStatusBar>
#include <QAbstractItemView>
#include <QHeaderView>
#include <QTabBar>
#include <QTabWidget>
#include <QTableWidget>
#include <QTableWidgetItem>
#include <QTextStream>
#include <QTimer>
#include <QTreeWidget>
#include <QTreeWidgetItem>
#include <QStandardPaths>
#include <QUrl>
#include <QVariant>
#include <QVBoxLayout>
#include <QWidget>
#include <algorithm>
#include <cmath>

MainWindow::MainWindow(QWidget *parent) : QMainWindow(parent) {
    setWindowTitle(QString::fromUtf8("冷坩埚数值模拟统一计算软件"));
    resize(1480, 920);

    const QString appDir = QCoreApplication::applicationDirPath();
    const QStringList exampleCandidates = {
        qEnvironmentVariable("OPHELIE_EXAMPLES_ROOT"),
        QDir(appDir).absoluteFilePath("../examples"),
        QDir(appDir).absoluteFilePath("examples"),
        QDir(appDir).absoluteFilePath("../../examples"),
        QDir(appDir).absoluteFilePath("../../../docs/ophelie/software/windows/examples"),
        QStringLiteral("D:/SPHinXsys-Github/SPHinXsys-source/docs/ophelie/software/windows/examples"),
        QDir(appDir).absoluteFilePath("../../../software/examples"), // legacy
        QStringLiteral("D:/SPHinXsys-Github/SPHinXsys-source/software/examples"), // legacy
    };
    examplesRoot_.clear();
    for (const auto &c : exampleCandidates) {
        if (!c.isEmpty() && QDir(c).exists()) {
            examplesRoot_ = QDir::cleanPath(c);
            break;
        }
    }
    if (examplesRoot_.isEmpty())
        examplesRoot_ = QDir::cleanPath(exampleCandidates.last());

    defaultBuildRoot_ = qEnvironmentVariable("OPHELIE_BUILD_ROOT", "D:/sxbuild");
    // Install zip: runtime/ next to examples/ is the build root and also holds tests/.
    repoRoot_ = QDir(examplesRoot_).absoluteFilePath("..");
    if (!QDir(repoRoot_ + "/tests").exists())
        repoRoot_ = QDir(examplesRoot_).absoluteFilePath("../..");
    if (!QDir(repoRoot_ + "/tests").exists() && QDir(defaultBuildRoot_ + "/tests").exists())
        repoRoot_ = defaultBuildRoot_;
    if (!QDir(repoRoot_ + "/tests").exists())
        repoRoot_ = "D:/SPHinXsys-Github/SPHinXsys-source";

    auto *central = new QWidget(this);
    setCentralWidget(central);
    auto *root = new QVBoxLayout(central);
    root->setContentsMargins(8, 8, 8, 8);
    root->setSpacing(6);

    // ========== Top: case selector + 专项算例 ==========
    auto *toolbar = new QHBoxLayout();
    toolbar->addWidget(new QLabel(QString::fromUtf8("工况"), this));
    exampleCombo_ = new QComboBox(this);
    exampleCombo_->setMinimumWidth(180);
    exampleCombo_->addItem(QString::fromUtf8("（请选择工况）"), QString());
    const QDir exDir(examplesRoot_);
    for (const auto &e : exDir.entryList(QDir::Dirs | QDir::NoDotAndDotDot)) {
        if (e == QLatin1String("validation"))
            continue; // listed in 专项算例 combo
        const QString label = (e == "mechanical-stirring")   ? QString::fromUtf8("机械搅拌")
                              : (e == "natural-convection") ? QString::fromUtf8("自然对流")
                                                            : e;
        exampleCombo_->addItem(label, e);
    }
    connect(exampleCombo_, qOverload<int>(&QComboBox::currentIndexChanged), this, &MainWindow::onExampleChanged);
    toolbar->addWidget(exampleCombo_);

    toolbar->addWidget(new QLabel(QString::fromUtf8("专项算例"), this));
    validationCombo_ = new QComboBox(this);
    validationCombo_->setMinimumWidth(200);
    validationCombo_->setToolTip(QString::fromUtf8(
        "专项算例参数只读。冷坩埚搅拌 EM / TEAM7 / FZG 常需先生成粒子（Reload）；\n"
        "短案可直接开始计算。对比写入 validation_report / 日志。"));
    validationCombo_->addItem(QString::fromUtf8("（无 — 使用左侧主工况）"), QString());
    static const QList<QPair<QString, QString>> kValidationItems = {
        {QString::fromUtf8("冷坩埚搅拌 EM"), QStringLiteral("french_stirring_em")},
        {QString::fromUtf8("TEAM7 A-phi"), QStringLiteral("team7_aphi")},
        {QString::fromUtf8("圆柱趋肤"), QStringLiteral("analytic_cylinder")},
        {QString::fromUtf8("方腔自然对流"), QStringLiteral("dvd_cavity")},
        {QString::fromUtf8("方腔加热"), QStringLiteral("cavity_heating")},
        {QString::fromUtf8("Zheng 共轭换热"), QStringLiteral("zheng_fig12")},
        {QString::fromUtf8("内域粘性二阶"), QStringLiteral("order_viscous")},
        {QString::fromUtf8("内域导热二阶"), QStringLiteral("order_heat")},
        {QString::fromUtf8("FZG 机械搅拌速度"), QStringLiteral("fzg_typec_piv")},
    };
    for (const auto &it : kValidationItems) {
        const QString casePath =
            examplesRoot_ + QStringLiteral("/validation/") + it.second + QStringLiteral("/case.json");
        if (QFileInfo::exists(casePath))
            validationCombo_->addItem(it.first, it.second);
    }
    connect(validationCombo_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onValidationChanged);
    toolbar->addWidget(validationCombo_);
    auto *btnSecondary = new QPushButton(QString::fromUtf8("二次开发…"), this);
    btnSecondary->setToolTip(QString::fromUtf8(
        "导出/导入浮力与桨本构官方模板，并触发 cmake 重编（甲方认可的 Linux 同口径）。"));
    connect(btnSecondary, &QPushButton::clicked, this, &MainWindow::openSecondaryDevDialog);
    toolbar->addWidget(btnSecondary);
    toolbar->addSpacing(16);
    toolbar->addWidget(new QLabel(QString::fromUtf8("计算设备"), this));
    deviceComboTop_ = new QComboBox(this);
    deviceComboTop_->addItem(QString::fromUtf8("CPU (SYCL)"), QStringLiteral("cpu"));
    deviceComboTop_->addItem(QString::fromUtf8("GPU (SYCL)"), QStringLiteral("gpu"));
    deviceComboTop_->setCurrentIndex(0);
    deviceComboTop_->setMinimumWidth(140);
    deviceComboTop_->setToolTip(QString::fromUtf8(
        "选择求解设备。默认 CPU。\n"
        "选 GPU 时需本机有可用 SYCL/CUDA GPU；无 GPU 不会静默改回 CPU。"));
    toolbar->addWidget(deviceComboTop_);
    toolbar->addStretch(1);
    root->addLayout(toolbar);

    // Shared VTK (reparented into the active workflow page).
    vtkView_ = new VtkViewWidget(this);
    vtkView_->hide();

    workflowTabs_ = new QTabWidget(this);
    workflowTabs_->setDocumentMode(true);
    workflowTabs_->setTabPosition(QTabWidget::North);

    // ==================== 1) 前处理 ====================
    auto *prePage = new QWidget(workflowTabs_);
    auto *preSplit = new QSplitter(Qt::Horizontal, prePage);
    auto *preRoot = new QVBoxLayout(prePage);
    preRoot->setContentsMargins(0, 0, 0, 0);
    preRoot->addWidget(preSplit);

    auto *preLeft = new QWidget(preSplit);
    preLeft->setMinimumWidth(220);
    preLeft->setMaximumWidth(320);
    auto *preLeftLay = new QVBoxLayout(preLeft);
    preLeftLay->addWidget(new QLabel(QString::fromUtf8("装配与粒子"), preLeft));
    stirCheck_ = new QCheckBox(QString::fromUtf8("启用机械搅拌（只读，由工况决定）"), preLeft);
    stirCheck_->setEnabled(false);
    preLeftLay->addWidget(stirCheck_);

    relaxBodyBox_ = new QGroupBox(QString::fromUtf8("生成粒子"), preLeft);
    auto *relaxLay = new QVBoxLayout(relaxBodyBox_);
    relaxNote_ = new QLabel(relaxBodyBox_);
    relaxNote_->setWordWrap(true);
    relaxNote_->setStyleSheet("color:#555;");
    relaxLay->addWidget(relaxNote_);
    relaxMeltCheck_ = new QCheckBox(QString::fromUtf8("流体粒子 / 熔体 GlassBody"), relaxBodyBox_);
    relaxMeltCheck_->setChecked(true);
    relaxRotorCheck_ = new QCheckBox(QString::fromUtf8("桨粒子 Rotor"), relaxBodyBox_);
    relaxRotorCheck_->setChecked(true);
    relaxWallCheck_ = new QCheckBox(QString::fromUtf8("壁面粒子 Wall"), relaxBodyBox_);
    relaxWallCheck_->setChecked(true);
    relaxLay->addWidget(relaxMeltCheck_);
    relaxLay->addWidget(relaxRotorCheck_);
    relaxLay->addWidget(relaxWallCheck_);
    connect(relaxMeltCheck_, &QCheckBox::toggled, this, &MainWindow::updateBodiesHint);
    connect(relaxRotorCheck_, &QCheckBox::toggled, this, &MainWindow::updateBodiesHint);
    connect(relaxWallCheck_, &QCheckBox::toggled, this, &MainWindow::updateBodiesHint);
    preLeftLay->addWidget(relaxBodyBox_);
    bodiesHint_ = new QLabel(QString::fromUtf8("将生成：—"), preLeft);
    bodiesHint_->setWordWrap(true);
    preLeftLay->addWidget(bodiesHint_);

    btnImportStl_ = new QPushButton(QString::fromUtf8("导入几何"), preLeft);
    btnImportStl_->setToolTip(QString::fromUtf8("导入 STL，或 STEP/IGES（后台经 OCCT 转为内部 STL）"));
    btnRelax_ = new QPushButton(QString::fromUtf8("生成粒子"), preLeft);
    btnRelax_->setStyleSheet("QPushButton{background:#1f9d8f;color:white;font-weight:600;padding:6px 12px;}");
    auto *btnOpen = new QPushButton(QString::fromUtf8("打开自定义项目…"), preLeft);
    auto *btnClear = new QPushButton(QString::fromUtf8("清除三维对象"), preLeft);
    connect(btnImportStl_, &QPushButton::clicked, this, &MainWindow::loadStlInView);
    connect(btnRelax_, &QPushButton::clicked, this, &MainWindow::runRelax);
    connect(btnOpen, &QPushButton::clicked, this, &MainWindow::openCase);
    connect(btnClear, &QPushButton::clicked, this, [this]() {
        if (vtkView_)
            vtkView_->clearView();
        updateBodiesHint();
    });
    preLeftLay->addWidget(btnImportStl_);
    preLeftLay->addWidget(btnRelax_);
    preLeftLay->addWidget(btnOpen);
    preLeftLay->addWidget(btnClear);
    preLeftLay->addStretch(1);
    preSplit->addWidget(preLeft);

    auto *preCenter = new QWidget(preSplit);
    auto *preCenterLay = new QVBoxLayout(preCenter);
    preCenterLay->setContentsMargins(0, 0, 0, 0);
    preViewTabBar_ = new QTabBar(preCenter);
    preViewTabBar_->addTab(QString::fromUtf8("几何"));
    preViewTabBar_->addTab(QString::fromUtf8("粒子"));
    preCenterLay->addWidget(preViewTabBar_);
    preViewHost_ = new QWidget(preCenter);
    auto *preHostLay = new QVBoxLayout(preViewHost_);
    preHostLay->setContentsMargins(0, 0, 0, 0);
    preCenterLay->addWidget(preViewHost_, 1);
    auto *preViewBar = new QHBoxLayout();
    preViewBar->addStretch(1);
    btnClip_ = new QPushButton(QString::fromUtf8("剖切"), preCenter);
    btnClip_->setCheckable(true);
    auto *btnResetPre = new QPushButton(QString::fromUtf8("重置视角"), preCenter);
    connect(btnClip_, &QPushButton::toggled, this, [this](bool on) {
        if (vtkView_)
            vtkView_->setClipEnabled(on);
    });
    connect(btnResetPre, &QPushButton::clicked, this, [this]() {
        if (vtkView_)
            vtkView_->resetCamera();
    });
    preViewBar->addWidget(btnClip_);
    preViewBar->addWidget(btnResetPre);
    preCenterLay->addLayout(preViewBar);
    connect(preViewTabBar_, &QTabBar::currentChanged, this, [this](int index) { showPreprocessView(index); });
    preSplit->addWidget(preCenter);

    auto *preRight = new QWidget(preSplit);
    preRight->setMinimumWidth(280);
    auto *preRightLay = new QVBoxLayout(preRight);
    paramPanel_ = new ParamPanel(preRight);
    info_ = new QPlainTextEdit(preRight);
    info_->setReadOnly(true);
    info_->setMaximumHeight(140);
    preRightLay->addWidget(paramPanel_, 3);
    preRightLay->addWidget(new QLabel(QString::fromUtf8("项目信息"), preRight));
    preRightLay->addWidget(info_, 1);
    preSplit->addWidget(preRight);
    preSplit->setStretchFactor(0, 1);
    preSplit->setStretchFactor(1, 4);
    preSplit->setStretchFactor(2, 2);
    preSplit->setSizes({240, 780, 360});
    workflowTabs_->addTab(prePage, QString::fromUtf8("前处理"));

    // ==================== 2) 计算 ====================
    auto *runPage = new QWidget(workflowTabs_);
    auto *runRoot = new QVBoxLayout(runPage);
    runRoot->setContentsMargins(0, 0, 0, 0);
    auto *runTop = new QHBoxLayout();
    // 计算设备下拉在顶栏（与 Linux 一致）；此处仅保留开始/停止。
    btnRun_ = new QPushButton(QString::fromUtf8("开始计算"), runPage);
    btnRun_->setStyleSheet("QPushButton{background:#1f9d8f;color:white;font-weight:600;padding:6px 14px;}");
    btnStop_ = new QPushButton(QString::fromUtf8("停止"), runPage);
    btnStop_->setEnabled(false);
    connect(btnRun_, &QPushButton::clicked, this, &MainWindow::runSolve);
    connect(btnStop_, &QPushButton::clicked, this, &MainWindow::stopSolver);
    runTop->addWidget(btnRun_);
    runTop->addWidget(btnStop_);
    runTop->addStretch(1);
    runRoot->addLayout(runTop);

    auto *runSplit = new QSplitter(Qt::Vertical, runPage);
    runViewHost_ = new QWidget(runSplit);
    auto *runHostLay = new QVBoxLayout(runViewHost_);
    runHostLay->setContentsMargins(0, 0, 0, 0);
    runSplit->addWidget(runViewHost_);

    auto *monitor = new QWidget(runSplit);
    auto *monLay = new QVBoxLayout(monitor);
    monLay->setContentsMargins(0, 0, 0, 0);
    monitorTabs_ = new QTabWidget(monitor);
    auto *stepPage = new QWidget(monitorTabs_);
    auto *stepPageLay = new QVBoxLayout(stepPage);
    stepPageLay->setContentsMargins(4, 4, 4, 4);
    auto *stepSummary = new QHBoxLayout();
    monitorPhysTime_ = new QLabel(QString::fromUtf8("t —"), stepPage);
    monitorStep_ = new QLabel(QString::fromUtf8("N —"), stepPage);
    monitorDt_ = new QLabel(QString::fromUtf8("dt —"), stepPage);
    monitorSolidDt_ = new QLabel(QString::fromUtf8("solid_sub —"), stepPage);
    monitorUmax_ = new QLabel(QString::fromUtf8("U_max —"), stepPage);
    monitorWall_ = new QLabel(QString::fromUtf8("wall —"), stepPage);
    for (auto *l : {monitorPhysTime_, monitorStep_, monitorDt_, monitorSolidDt_, monitorUmax_, monitorWall_}) {
        l->setMinimumWidth(110);
        l->setStyleSheet("font-family: Consolas, 'Courier New', monospace;");
        stepSummary->addWidget(l);
    }
    stepSummary->addStretch(1);
    stepPageLay->addLayout(stepSummary);
    stepLiveLine_ = new QLabel(QString::fromUtf8("（等待求解器进度行…）"), stepPage);
    stepLiveLine_->setWordWrap(true);
    stepLiveLine_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    stepLiveLine_->setStyleSheet(
        "font-family: Consolas, 'Courier New', monospace; background:#111; color:#d8ffe0; padding:6px;");
    stepPageLay->addWidget(stepLiveLine_);
    stepHistoryHint_ = new QLabel(
        QString::fromUtf8("上方为最新一行（与终端同口径）；下表按进度追加。"
                          "搅拌显示 adv/dt/solid_sub；自然对流显示 N/U_max/T（无固体列）。"
                          "EM Phase A 可能数分钟只有阶段行，属正常。"),
        stepPage);
    stepHistoryHint_->setWordWrap(true);
    stepHistoryHint_->setStyleSheet("color:#666;");
    stepPageLay->addWidget(stepHistoryHint_);
    stepHistoryTable_ = new QTableWidget(0, 0, stepPage);
    stepHistoryTable_->horizontalHeader()->setStretchLastSection(true);
    stepHistoryTable_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    stepHistoryTable_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    stepHistoryTable_->setSelectionBehavior(QAbstractItemView::SelectRows);
    stepHistoryTable_->setAlternatingRowColors(true);
    stepHistoryTable_->verticalHeader()->setVisible(false);
    stepPageLay->addWidget(stepHistoryTable_, 1);
    configureStepHistoryColumns();
    monitorTabs_->addTab(stepPage, QString::fromUtf8("时间步"));

    auto *residPage = new QWidget(monitorTabs_);
    auto *residLay = new QVBoxLayout(residPage);
    residLay->setContentsMargins(4, 4, 4, 4);
    auto *monTop = new QHBoxLayout();
    monTop->addWidget(new QLabel(QString::fromUtf8("监控文件"), residPage));
    monitorFileCombo_ = new QComboBox(residPage);
    monTop->addWidget(monitorFileCombo_, 2);
    monTop->addWidget(new QLabel(QString::fromUtf8("曲线量"), residPage));
    monitorYCombo_ = new QComboBox(residPage);
    monTop->addWidget(monitorYCombo_, 1);
    auto *btnRefreshMon = new QPushButton(QString::fromUtf8("刷新"), residPage);
    monTop->addWidget(btnRefreshMon);
    residLay->addLayout(monTop);
    monitorPlot_ = new MonitorPlotWidget(residPage);
    residLay->addWidget(monitorPlot_, 2);
    residLog_ = new QPlainTextEdit(residPage);
    residLog_->setReadOnly(true);
    residLog_->setMaximumBlockCount(400);
    residLog_->setMaximumHeight(120);
    residLay->addWidget(residLog_, 1);
    connect(btnRefreshMon, &QPushButton::clicked, this, &MainWindow::refreshMonitorCsv);
    connect(monitorFileCombo_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onMonitorFileChanged);
    connect(monitorYCombo_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onMonitorYColumnChanged);
    connect(monitorTabs_, &QTabWidget::currentChanged, this, [this](int idx) {
        if (monitorTabs_ && monitorTabs_->tabText(idx).contains(QString::fromUtf8("监控")))
            refreshMonitorCsv();
    });
    monitorTabs_->addTab(residPage, QString::fromUtf8("监控"));
    log_ = new QPlainTextEdit(monitorTabs_);
    log_->setReadOnly(true);
    log_->setMaximumBlockCount(5000);
    monitorTabs_->addTab(log_, QString::fromUtf8("日志"));
    monLay->addWidget(monitorTabs_);
    runSplit->addWidget(monitor);
    runSplit->setStretchFactor(0, 3);
    runSplit->setStretchFactor(1, 2);
    runSplit->setSizes({420, 280});
    runRoot->addWidget(runSplit, 1);
    workflowTabs_->addTab(runPage, QString::fromUtf8("计算"));

    // ==================== 3) 后处理 ====================
    auto *postPage = new QWidget(workflowTabs_);
    auto *postSplit = new QSplitter(Qt::Horizontal, postPage);
    auto *postRoot = new QVBoxLayout(postPage);
    postRoot->setContentsMargins(0, 0, 0, 0);
    postRoot->addWidget(postSplit);

    auto *postLeft = new QWidget(postSplit);
    postLeft->setMinimumWidth(260);
    postLeft->setMaximumWidth(420);
    auto *postLeftLay = new QVBoxLayout(postLeft);
    postLeftLay->addWidget(new QLabel(QString::fromUtf8("结果帧"), postLeft));
    auto *seriesRow = new QHBoxLayout();
    seriesRow->addWidget(new QLabel(QString::fromUtf8("序列"), postLeft));
    resultsSeriesCombo_ = new QComboBox(postLeft);
    seriesRow->addWidget(resultsSeriesCombo_, 1);
    postLeftLay->addLayout(seriesRow);

    auto *frameRow = new QHBoxLayout();
    btnResultPrev_ = new QPushButton(QString::fromUtf8("上一帧"), postLeft);
    btnResultNext_ = new QPushButton(QString::fromUtf8("下一帧"), postLeft);
    resultsFrameSlider_ = new QSlider(Qt::Horizontal, postLeft);
    resultsFrameSlider_->setMinimum(0);
    resultsFrameSlider_->setMaximum(0);
    resultsFrameLabel_ = new QLabel(QString::fromUtf8("帧 —"), postLeft);
    resultsFrameLabel_->setMinimumWidth(100);
    frameRow->addWidget(btnResultPrev_);
    frameRow->addWidget(resultsFrameSlider_, 1);
    frameRow->addWidget(btnResultNext_);
    postLeftLay->addLayout(frameRow);
    postLeftLay->addWidget(resultsFrameLabel_);

    resultsTree_ = new QTreeWidget(postLeft);
    resultsTree_->setHeaderHidden(true);
    resultsTree_->setRootIsDecorated(true);
    resultsTree_->setAnimated(true);
    resultsTree_->setExpandsOnDoubleClick(false);
    resultsTree_->setToolTip(QString::fromUtf8("按体/序列折叠。点左侧 + 展开某一帧；双击加载。"));
    postLeftLay->addWidget(resultsTree_, 1);
    auto *btnRefreshRes = new QPushButton(QString::fromUtf8("刷新列表"), postLeft);
    auto *btnLoadFrame = new QPushButton(QString::fromUtf8("加载当前帧"), postLeft);
    auto *btnResDir = new QPushButton(QString::fromUtf8("打开结果目录"), postLeft);
    auto *btnVtp = new QPushButton(QString::fromUtf8("加载 VTP…"), postLeft);
    btnParaView_ = new QPushButton(QString::fromUtf8("在 ParaView 中打开"), postLeft);
    connect(btnRefreshRes, &QPushButton::clicked, this, &MainWindow::refreshResultsList);
    connect(btnLoadFrame, &QPushButton::clicked, this, [this]() { loadSelectedResultFrame(true); });
    connect(btnResDir, &QPushButton::clicked, this, &MainWindow::openOutputDir);
    connect(btnVtp, &QPushButton::clicked, this, &MainWindow::loadVtpInView);
    connect(btnParaView_, &QPushButton::clicked, this, &MainWindow::openInParaView);
    connect(resultsSeriesCombo_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onResultSeriesChanged);
    connect(resultsFrameSlider_, &QSlider::valueChanged, this, &MainWindow::onResultFrameChanged);
    connect(resultsFrameSlider_, &QSlider::sliderReleased, this, [this]() { loadSelectedResultFrame(false); });
    connect(btnResultPrev_, &QPushButton::clicked, this, [this]() {
        if (resultsFrameSlider_)
            resultsFrameSlider_->setValue(resultsFrameSlider_->value() - 1);
    });
    connect(btnResultNext_, &QPushButton::clicked, this, [this]() {
        if (resultsFrameSlider_)
            resultsFrameSlider_->setValue(resultsFrameSlider_->value() + 1);
    });
    connect(resultsTree_, &QTreeWidget::itemDoubleClicked, this, [this](QTreeWidgetItem *item, int) {
        if (!item || !vtkView_)
            return;
        const QString path = item->data(0, Qt::UserRole).toString();
        if (path.isEmpty()) {
            item->setExpanded(!item->isExpanded());
            return;
        }
        if (vtkView_->addVtp(path, QString::fromUtf8("粒子:") + QFileInfo(path).fileName(), true)) {
            appendLog(QString::fromUtf8("后处理加载: ") + path);
            vtkView_->focusCameraOnParticles();
            if (workflowTabs_)
                workflowTabs_->setCurrentIndex(2);
            placeVtkInHost(postViewHost_);
        }
    });
    postLeftLay->addWidget(btnRefreshRes);
    postLeftLay->addWidget(btnLoadFrame);
    postLeftLay->addWidget(btnResDir);
    postLeftLay->addWidget(btnVtp);
    postLeftLay->addWidget(btnParaView_);
    postSplit->addWidget(postLeft);

    postViewHost_ = new QWidget(postSplit);
    auto *postHostLay = new QVBoxLayout(postViewHost_);
    postHostLay->setContentsMargins(0, 0, 0, 0);
    postSplit->addWidget(postViewHost_);
    postSplit->setStretchFactor(0, 1);
    postSplit->setStretchFactor(1, 3);
    postSplit->setSizes({320, 900});
    workflowTabs_->addTab(postPage, QString::fromUtf8("后处理"));

    connect(workflowTabs_, &QTabWidget::currentChanged, this, &MainWindow::onWorkflowPageChanged);
    root->addWidget(workflowTabs_, 1);

    connect(paramPanel_, &ParamPanel::particleSpacingChanged, this, [this](double dp) {
        if (vtkView_)
            vtkView_->setParticleRadius(dp * 0.5);
        updateActionButtonLabels();
    });
    connect(paramPanel_, &ParamPanel::parametersChanged, this, [this]() {
        updateActionButtonLabels();
        updateParametricCruciblePreview();
        updatePaddleHeightPreview();
        if (deviceComboTop_ && paramPanel_) {
            const int idx = deviceComboTop_->findData(paramPanel_->syclDevice());
            if (idx >= 0 && deviceComboTop_->currentIndex() != idx) {
                const QSignalBlocker b(deviceComboTop_);
                deviceComboTop_->setCurrentIndex(idx);
            }
        }
    });
    connect(paramPanel_, &ParamPanel::checkRequested, this, &MainWindow::checkInputs);
    connect(paramPanel_, &ParamPanel::saveRequested, this, &MainWindow::saveCaseJson);
    connect(paramPanel_, &ParamPanel::pickCheckpointRequested, this, &MainWindow::pickExistingCheckpoint);
    connect(deviceComboTop_, qOverload<int>(&QComboBox::currentIndexChanged), this, [this](int) {
        if (paramPanel_)
            paramPanel_->setSyclDevice(deviceComboTop_->currentData().toString());
        if (project_)
            syncParamsToProject();
        updateActionButtonLabels();
    });

    solver_ = new SolverProcess(this);
    connect(solver_, &SolverProcess::logLine, this, &MainWindow::appendLog);
    connect(solver_, &SolverProcess::finished, this, [this](int code, QProcess::ExitStatus) {
        onSolverFinished(code);
    });
    connect(solver_, &SolverProcess::failedToStart, this, [this](const QString &err) {
        setBusy(false);
        lastStage_.clear();
        appendLog(QString::fromUtf8("启动失败: ") + err);
        QMessageBox::critical(this, QString::fromUtf8("启动失败"), err);
    });

    wallClockTimer_ = new QTimer(this);
    wallClockTimer_->setInterval(500);
    connect(wallClockTimer_, &QTimer::timeout, this, &MainWindow::tickWallClock);

    rebuildRelaxBodyOptions();
    updateMonitorIdle();
    placeVtkInHost(preViewHost_);
    showPreprocessView(0);
    statusBar()->showMessage(QString::fromUtf8("就绪 — 请选择工况"));
    updateActionButtonLabels();
}

void MainWindow::appendLog(const QString &line) {
    log_->appendPlainText(line);
    parseMonitorFromLogLine(line);
}

void MainWindow::parseMonitorFromLogLine(const QString &line) {
    static const QRegularExpression reStir(
        R"(adv\s*=\s*(\d+)\s+t\s*=\s*([0-9eE+\-.]+)\s+dt\s*=\s*([0-9eE+\-.]+))",
        QRegularExpression::CaseInsensitiveOption);
    static const QRegularExpression reSolidSub(
        R"(solid_sub\s*=\s*(\d+))", QRegularExpression::CaseInsensitiveOption);
    static const QRegularExpression reNc(
        R"(\[ophelie\]\[stage4\.1\]\s+N\s*=\s*(\d+)\s+t\s*=\s*([0-9eE+\-.]+))");
    static const QRegularExpression reRelax(
        R"(\bstep\s+(\d+)(?:\s*/\s*(\d+))?)");
    static const QRegularExpression reDtRelax(R"(dt_relax\s*=\s*([0-9eE+\-.]+))");
    static const QRegularExpression reDone(
        R"(done\s+t\s*=\s*([0-9eE+\-.]+).*?\bwall_s\s*=\s*([0-9eE+\-.]+))");
    static const QRegularExpression reWall(R"(\bwall_s\s*=\s*([0-9eE+\-.]+))");
    static const QRegularExpression reUmax(
        R"(\bu_max\s*=\s*([0-9eE+\-.]+))", QRegularExpression::CaseInsensitiveOption);
    static const QRegularExpression reTmean(
        R"(\bT_mean\s*=\s*([0-9eE+\-.]+))", QRegularExpression::CaseInsensitiveOption);
    static const QRegularExpression reDT(
        R"(\bdT\s*=\s*([0-9eE+\-.]+))", QRegularExpression::CaseInsensitiveOption);
    static const QRegularExpression reTip(
        R"(\btip\s*=\s*([0-9eE+\-.]+))", QRegularExpression::CaseInsensitiveOption);
    static const QRegularExpression reAbort(
        R"(\[ophelie\]\[doc224\]\[numerical-abort\]\s+(\S+).*?\bt\s*=\s*([0-9eE+\-.]+).*?\bU_max\s*=\s*([0-9eE+\-.]+).*?\bgate\s*=\s*([0-9eE+\-.]+))");
    static const QRegularExpression reEmStage(
        R"(\[ophelie\]\[client-f1\]\s+(EM phase A start|EM handoff|heated elastic FSI start|building flow FSI))");
    static const QRegularExpression rePhiPcg(R"(>>> phi_pcg)");

    const bool stirring = project_ && project_->stirringEnabled;
    auto cap = [&](const QRegularExpression &re) -> QString {
        const auto m = re.match(line);
        return m.hasMatch() ? m.captured(1) : QString();
    };

    if (const auto ma = reAbort.match(line); ma.hasMatch()) {
        lastNumericalAbort_ = QString::fromUtf8(
                                  "数值安全门控触发：%1\n物理时间 t=%2 s，U_max=%3 m/s，门限 gate=%4 m/s。")
                                  .arg(ma.captured(1), ma.captured(2), ma.captured(3), ma.captured(4));
        if (monitorPhysTime_)
            monitorPhysTime_->setText(QStringLiteral("t %1").arg(ma.captured(2)));
        if (monitorUmax_)
            monitorUmax_->setText(QStringLiteral("U_max %1").arg(ma.captured(3)));
        setStepLiveStatus(line.trimmed());
        statusBar()->showMessage(QString::fromUtf8("数值门控：U_max 超限"), 8000);
        return;
    }

    if (const auto ms = reEmStage.match(line); ms.hasMatch()) {
        const QString stage = ms.captured(1);
        setStepLiveStatus(QString::fromUtf8("[阶段] %1").arg(stage));
        if (monitorStep_)
            monitorStep_->setText(QString::fromUtf8("阶段 %1").arg(stage));
        if (monitorPhysTime_)
            monitorPhysTime_->setText(QString::fromUtf8("t （EM/装配）"));
        // Stage rows: only into live line / header — not fake progress samples.
        statusBar()->showMessage(QString::fromUtf8("搅拌加热：%1").arg(stage), 5000);
        return;
    }
    if (rePhiPcg.match(line).hasMatch()) {
        setStepLiveStatus(QString::fromUtf8("[阶段] EM φ-PCG …"));
        if (monitorStep_)
            monitorStep_->setText(QString::fromUtf8("阶段 EM φ-PCG"));
        statusBar()->showMessage(QString::fromUtf8("电磁 φ-PCG 进行中（CPU 可能数分钟）…"), 4000);
        return;
    }

    if (const auto m = reDone.match(line); m.hasMatch()) {
        if (monitorPhysTime_)
            monitorPhysTime_->setText(QStringLiteral("t %1").arg(m.captured(1)));
        if (monitorWall_)
            monitorWall_->setText(QStringLiteral("wall %1").arg(m.captured(2)));
        setStepLiveStatus(line.trimmed());
        return;
    }

    // --- Stirring F0/F1 progress ---
    if (const auto m = reStir.match(line); m.hasMatch()) {
        const QString adv = m.captured(1);
        const QString t = m.captured(2);
        const QString dt = m.captured(3);
        const QString solid = cap(reSolidSub);
        const QString umax = cap(reUmax);
        const QString tip = cap(reTip);
        const QString tmean = cap(reTmean);
        QString wall = cap(reWall);
        if (wall.isEmpty() && solveWallTimer_.isValid())
            wall = QString::number(solveWallTimer_.elapsed() / 1000.0, 'f', 1);

        if (monitorStep_)
            monitorStep_->setText(QStringLiteral("adv %1").arg(adv));
        if (monitorPhysTime_)
            monitorPhysTime_->setText(QStringLiteral("t %1").arg(t));
        if (monitorDt_)
            monitorDt_->setText(QStringLiteral("dt %1").arg(dt));
        if (monitorSolidDt_) {
            monitorSolidDt_->setVisible(true);
            monitorSolidDt_->setText(solid.isEmpty() ? QString::fromUtf8("solid_sub —")
                                                     : QStringLiteral("solid_sub %1").arg(solid));
        }
        if (monitorUmax_)
            monitorUmax_->setText(umax.isEmpty() ? QString::fromUtf8("U_max —")
                                                 : QStringLiteral("U_max %1").arg(umax));
        if (monitorWall_ && !wall.isEmpty())
            monitorWall_->setText(QStringLiteral("wall %1").arg(wall));

        setStepLiveStatus(line.trimmed());

        const qint64 advN = adv.toLongLong();
        if (advN != lastAdvStep_) {
            lastAdvStep_ = advN;
            // # | t | adv | dt | solid_sub | U_max | tip | wall
            appendStepHistoryRow({t, adv, dt, solid.isEmpty() ? QString::fromUtf8("—") : solid,
                                  umax.isEmpty() ? QString::fromUtf8("—") : umax,
                                  tip.isEmpty() ? (tmean.isEmpty() ? QString::fromUtf8("—") : tmean) : tip,
                                  wall.isEmpty() ? QString::fromUtf8("—") : wall});
        }

        if (monitorPlot_ && !t.isEmpty() && !umax.isEmpty()) {
            bool okT = false, okY = false;
            const double tv = t.toDouble(&okT);
            const double yv = umax.toDouble(&okY);
            if (okT && okY)
                monitorPlot_->appendLiveSample(tv, yv, QStringLiteral("U_max"));
        }
        return;
    }

    // --- NC progress ---
    if (const auto m = reNc.match(line); m.hasMatch()) {
        const QString n = m.captured(1);
        const QString t = m.captured(2);
        const QString umax = cap(reUmax);
        const QString tmean = cap(reTmean);
        const QString dT = cap(reDT);
        QString wall = cap(reWall);
        if (wall.isEmpty() && solveWallTimer_.isValid())
            wall = QString::number(solveWallTimer_.elapsed() / 1000.0, 'f', 1);

        if (monitorStep_)
            monitorStep_->setText(QStringLiteral("N %1").arg(n));
        if (monitorPhysTime_)
            monitorPhysTime_->setText(QStringLiteral("t %1").arg(t));
        if (monitorDt_)
            monitorDt_->setText(QString::fromUtf8("dt —"));
        if (monitorSolidDt_)
            monitorSolidDt_->setVisible(false);
        if (monitorUmax_)
            monitorUmax_->setText(umax.isEmpty() ? QString::fromUtf8("U_max —")
                                                 : QStringLiteral("U_max %1").arg(umax));
        if (monitorWall_ && !wall.isEmpty())
            monitorWall_->setText(QStringLiteral("wall %1").arg(wall));

        setStepLiveStatus(line.trimmed());

        const qint64 nStep = n.toLongLong();
        if (nStep != lastAdvStep_) {
            lastAdvStep_ = nStep;
            // # | t | N | U_max | T_mean | dT | wall
            appendStepHistoryRow({t, n, umax.isEmpty() ? QString::fromUtf8("—") : umax,
                                  tmean.isEmpty() ? QString::fromUtf8("—") : tmean,
                                  dT.isEmpty() ? QString::fromUtf8("—") : dT,
                                  wall.isEmpty() ? QString::fromUtf8("—") : wall});
        }

        if (monitorPlot_ && !t.isEmpty() && !umax.isEmpty()) {
            bool okT = false, okY = false;
            const double tv = t.toDouble(&okT);
            const double yv = umax.toDouble(&okY);
            if (okT && okY)
                monitorPlot_->appendLiveSample(tv, yv, QStringLiteral("U_max"));
        }
        return;
    }

    // --- Relax ---
    if (lastStage_ == QLatin1String("relax")) {
        if (const auto m = reRelax.match(line); m.hasMatch()) {
            const QString step = m.captured(2).isEmpty() ? m.captured(1) : (m.captured(1) + "/" + m.captured(2));
            if (monitorStep_)
                monitorStep_->setText(QStringLiteral("step %1").arg(step));
            if (monitorPhysTime_)
                monitorPhysTime_->setText(QString::fromUtf8("t （松弛）"));
            const QString dtr = cap(reDtRelax);
            if (monitorDt_ && !dtr.isEmpty())
                monitorDt_->setText(QStringLiteral("dt_relax %1").arg(dtr));
            if (monitorSolidDt_)
                monitorSolidDt_->setVisible(false);
            setStepLiveStatus(line.trimmed());
            appendStepHistoryRow({QString::fromUtf8("—"), step,
                                  dtr.isEmpty() ? QString::fromUtf8("—") : dtr,
                                  QString::fromUtf8("—"), QString::fromUtf8("—"),
                                  solveWallTimer_.isValid()
                                      ? QString::number(solveWallTimer_.elapsed() / 1000.0, 'f', 1)
                                      : QString::fromUtf8("—")});
            return;
        }
    }

    Q_UNUSED(stirring);
}

QStringList MainWindow::resultSearchDirs() const {
    QStringList dirs;
    if (!project_)
        return dirs;
    dirs << workingDirForExe(project_->relaxExe) + "/output";
    dirs << workingDirForExe(project_->relaxExe) + "/output_backup";
    const QString runBin = workingDirForExe(resolveRunExe());
    dirs << runBin + "/output";
    dirs << runBin + "/output_backup";
    dirs << runBin + "/output/frames";
    if (project_->stirringEnabled) {
        dirs << defaultBuildRoot_ + "/windows_runs/desktop_F0_smoke";
        dirs << defaultBuildRoot_ + "/windows_runs/desktop_F1_heat";
    }
    return dirs;
}

void MainWindow::refreshResultsList() {
    if (!resultsTree_)
        return;
    resultsTree_->clear();
    resultSeriesFrames_.clear();
    if (resultsSeriesCombo_) {
        const QSignalBlocker b(resultsSeriesCombo_);
        resultsSeriesCombo_->clear();
    }
    if (resultsFrameSlider_) {
        const QSignalBlocker b(resultsFrameSlider_);
        resultsFrameSlider_->setMaximum(0);
        resultsFrameSlider_->setValue(0);
    }
    if (resultsFrameLabel_)
        resultsFrameLabel_->setText(QString::fromUtf8("帧 —"));

    if (!project_) {
        auto *empty = new QTreeWidgetItem(resultsTree_);
        empty->setText(0, QString::fromUtf8("（未加载工况）"));
        return;
    }

    auto isDomainOnly = [](const QString &name) {
        return name.contains("ShapeSPH", Qt::CaseInsensitive) ||
               name.contains("SystemDomain", Qt::CaseInsensitive);
    };
    auto seriesKey = [](const QString &baseName) {
        const int ite = baseName.indexOf("_ite_");
        if (ite > 0)
            return baseName.left(ite);
        // ThermocoupleProbe_0000000000 etc.
        static const QRegularExpression reNum(R"(_(\d{6,})$)");
        const auto m = reNum.match(baseName);
        if (m.hasMatch())
            return baseName.left(m.capturedStart());
        return baseName;
    };
    auto frameIndex = [](const QString &baseName) {
        const int ite = baseName.indexOf("_ite_");
        if (ite > 0)
            return baseName.mid(ite + 5).toInt();
        static const QRegularExpression reNum(R"(_(\d{6,})$)");
        const auto m = reNum.match(baseName);
        if (m.hasMatch())
            return m.captured(1).toInt();
        return -1;
    };

    QMap<QString, QList<QPair<int, QString>>> series; // key -> (frameIdx, path)
    for (const auto &dirPath : resultSearchDirs()) {
        QDir dir(dirPath);
        if (!dir.exists())
            continue;
        const auto infos = dir.entryInfoList({"*.vtp"}, QDir::Files, QDir::Time);
        for (const auto &fi : infos) {
            if (isDomainOnly(fi.fileName()))
                continue;
            const QString key = seriesKey(fi.completeBaseName());
            const int fr = frameIndex(fi.completeBaseName());
            series[key].append({fr >= 0 ? fr : static_cast<int>(fi.lastModified().toSecsSinceEpoch()),
                                fi.absoluteFilePath()});
        }
    }

    QStringList keys = series.keys();
    std::sort(keys.begin(), keys.end(), [](const QString &a, const QString &b) {
        auto rank = [](const QString &s) {
            const QString l = s.toLower();
            if (l.contains(QLatin1String("glass")) || l.contains(QLatin1String("melt")))
                return 0;
            if (l.contains(QLatin1String("rotor")) || l.contains(QLatin1String("paddle")))
                return 1;
            return 2;
        };
        const int ra = rank(a);
        const int rb = rank(b);
        if (ra != rb)
            return ra < rb;
        return a < b;
    });

    for (const QString &key : keys) {
        auto frames = series.value(key);
        std::sort(frames.begin(), frames.end(),
                  [](const QPair<int, QString> &a, const QPair<int, QString> &b) { return a.first < b.first; });
        QStringList paths;
        QMap<int, QString> uniq;
        for (const auto &p : frames)
            uniq[p.first] = p.second;
        for (auto u = uniq.begin(); u != uniq.end(); ++u)
            paths << u.value();
        if (paths.isEmpty())
            continue;
        resultSeriesFrames_.push_back(paths);
        if (resultsSeriesCombo_)
            resultsSeriesCombo_->addItem(
                QString::fromUtf8("%1（%2 帧）").arg(key).arg(paths.size()), key);

        auto *root = new QTreeWidgetItem(resultsTree_);
        root->setText(0, QString::fromUtf8("%1（%2 帧）").arg(key).arg(paths.size()));
        root->setToolTip(0, QString::fromUtf8("点左侧 + 展开各帧"));
        for (int i = 0; i < paths.size(); ++i) {
            auto *child = new QTreeWidgetItem(root);
            child->setText(0, QString::fromUtf8("帧 %1/%2  %3")
                                  .arg(i + 1)
                                  .arg(paths.size())
                                  .arg(QFileInfo(paths[i]).fileName()));
            child->setData(0, Qt::UserRole, paths[i]);
            child->setToolTip(0, paths[i]);
        }
        root->setExpanded(false);
    }
    if (resultsTree_->topLevelItemCount() == 0) {
        auto *empty = new QTreeWidgetItem(resultsTree_);
        empty->setText(0, QString::fromUtf8("（暂无粒子/结果 VTP）"));
    }

    if (resultsSeriesCombo_ && resultsSeriesCombo_->count() > 0)
        onResultSeriesChanged(0);

    // Linux post: opening the result list also draws the latest frame.
    bool anyParticle = false;
    if (vtkView_) {
        for (const auto &pl : vtkView_->particleLayers()) {
            if (!pl.second.isEmpty()) {
                anyParticle = true;
                break;
            }
        }
    }
    if (!anyParticle && !resultSeriesFrames_.isEmpty())
        loadSelectedResultFrame(true);
}

void MainWindow::onResultSeriesChanged(int index) {
    if (!resultsFrameSlider_ || index < 0 || index >= resultSeriesFrames_.size())
        return;
    const auto &frames = resultSeriesFrames_[index];
    const QSignalBlocker b(resultsFrameSlider_);
    resultsFrameSlider_->setMinimum(0);
    resultsFrameSlider_->setMaximum(qMax(0, frames.size() - 1));
    resultsFrameSlider_->setValue(frames.size() - 1); // newest
    onResultFrameChanged(resultsFrameSlider_->value());
}

void MainWindow::onResultFrameChanged(int index) {
    const int s = resultsSeriesCombo_ ? resultsSeriesCombo_->currentIndex() : -1;
    if (s < 0 || s >= resultSeriesFrames_.size())
        return;
    const auto &frames = resultSeriesFrames_[s];
    if (index < 0 || index >= frames.size())
        return;
    const QString path = frames[index];
    if (resultsFrameLabel_) {
        resultsFrameLabel_->setText(
            QString::fromUtf8("帧 %1/%2").arg(index + 1).arg(frames.size()));
    }
    // Highlight matching tree row if present.
    if (resultsTree_) {
        for (int i = 0; i < resultsTree_->topLevelItemCount(); ++i) {
            auto *root = resultsTree_->topLevelItem(i);
            if (!root)
                continue;
            for (int c = 0; c < root->childCount(); ++c) {
                auto *it = root->child(c);
                if (it && it->data(0, Qt::UserRole).toString() == path) {
                    resultsTree_->setCurrentItem(it);
                    break;
                }
            }
        }
    }
}

void MainWindow::loadSelectedResultFrame(bool resetCam) {
    const int s = resultsSeriesCombo_ ? resultsSeriesCombo_->currentIndex() : -1;
    const int f = resultsFrameSlider_ ? resultsFrameSlider_->value() : -1;
    if (!vtkView_ || s < 0 || s >= resultSeriesFrames_.size())
        return;
    const auto &frames = resultSeriesFrames_[s];
    if (f < 0 || f >= frames.size())
        return;
    const QString path = frames[f];
    if (vtkView_->addVtp(path, QString::fromUtf8("粒子:") + QFileInfo(path).fileName(), resetCam)) {
        appendLog(QString::fromUtf8("加载结果帧: ") + path);
        if (project_ && project_->isValidation)
            vtkView_->fitParticleRadiusToCloud();
        vtkView_->focusCameraOnParticles();
        statusBar()->showMessage(QString::fromUtf8("已加载 %1").arg(QFileInfo(path).fileName()));
    }
}

QStringList MainWindow::monitorCsvCandidates() const {
    QStringList out;
    QStringList dirs;
    if (project_) {
        // Prefer the exe that matches current heating mode (F1 vs F0).
        dirs << workingDirForExe(resolveRunExe()) + "/output";
        dirs << workingDirForExe(project_->runExe) + "/output";
        dirs << workingDirForExe(project_->relaxExe) + "/output";
        if (project_->stirringEnabled) {
            dirs << defaultBuildRoot_ + "/windows_runs/desktop_F1_heat";
            dirs << defaultBuildRoot_ + "/windows_runs/desktop_F0_smoke_2026-11-22";
            dirs << defaultBuildRoot_ + "/windows_runs/desktop_F0_smoke";
        } else {
            dirs << defaultBuildRoot_ + "/windows_runs/desktop_nc_smoke_2026-11-22";
            dirs << defaultBuildRoot_ + "/windows_runs/desktop_NC_heat";
        }
    } else {
        dirs << defaultBuildRoot_ + "/windows_runs/desktop_F0_smoke_2026-11-22";
        dirs << defaultBuildRoot_ + "/windows_runs/desktop_nc_smoke_2026-11-22";
    }

    const QStringList patterns = {
        "*monitor*.csv",
        "*energy_budget*.csv",
        "*spatial_stats*.csv",
    };
    QSet<QString> seen;
    for (const auto &dirPath : dirs) {
        QDir dir(dirPath);
        if (!dir.exists())
            continue;
        for (const auto &pat : patterns) {
            const auto infos = dir.entryInfoList(QStringList{pat}, QDir::Files, QDir::Time);
            for (const auto &fi : infos) {
                const QString abs = fi.absoluteFilePath();
                if (seen.contains(abs))
                    continue;
                seen.insert(abs);
                out << abs;
            }
        }
    }
    return out;
}

void MainWindow::refreshMonitorCsv() {
    if (!monitorFileCombo_ || !monitorPlot_)
        return;
    const QString prev = monitorFileCombo_->currentData().toString();
    QStringList files = monitorCsvCandidates();
    // Prefer the current mode's monitor CSV; never let a stale NC file win during stirring.
    const bool stirring = project_ && project_->stirringEnabled;
    const bool heated = paramPanel_ && paramPanel_->heatingEnabled();
    auto scorePath = [stirring, heated](const QString &p) {
        const QString n = QFileInfo(p).fileName().toLower();
        int s = 0;
        if (stirring) {
            if (heated && (n.contains("client_f1") || n.contains("heated")))
                s += 120;
            else if (n.contains("client_f0") || n.contains("elastic_fsi"))
                s += heated ? 40 : 120;
            if (n.contains("natural_convection"))
                s -= 80;
        } else {
            if (n.contains("natural_convection_monitor"))
                s += 120;
            if (n.contains("client_f0") || n.contains("client_f1") || n.contains("heated_elastic"))
                s -= 80;
        }
        if (n.contains("monitor"))
            s += 50;
        else if (n.contains("energy_budget"))
            s += 10;
        QFile f(p);
        if (f.open(QIODevice::ReadOnly | QIODevice::Text)) {
            int lines = 0;
            QTextStream in(&f);
            while (!in.atEnd()) {
                if (!in.readLine().trimmed().isEmpty())
                    ++lines;
                if (lines > 40)
                    break;
            }
            s += qMin(lines, 40); // data rows beat header-only
        }
        return s;
    };
    std::sort(files.begin(), files.end(), [&](const QString &a, const QString &b) {
        return scorePath(a) > scorePath(b);
    });
    {
        const QSignalBlocker b(monitorFileCombo_);
        monitorFileCombo_->clear();
        for (const auto &f : files)
            monitorFileCombo_->addItem(QFileInfo(f).fileName(), f);
    }
    if (files.isEmpty()) {
        if (residLog_)
            residLog_->setPlainText(QString::fromUtf8("未找到监控 CSV（计算完成后会出现在 output/）。"));
        monitorPlot_->loadCsv(QString());
        if (monitorYCombo_)
            monitorYCombo_->clear();
        return;
    }
    int idx = 0;
    if (!prev.isEmpty()) {
        const int found = monitorFileCombo_->findData(prev);
        // Keep previous only if it still ranks near the top / has data; else take best.
        if (found >= 0 && scorePath(prev) >= scorePath(files.first()) - 5)
            idx = found;
    }
    monitorFileCombo_->setCurrentIndex(idx);
    onMonitorFileChanged(idx);
}

void MainWindow::onMonitorFileChanged(int index) {
    if (!monitorPlot_ || !monitorFileCombo_ || index < 0)
        return;
    const QString path = monitorFileCombo_->itemData(index).toString();
    if (path.isEmpty() || !monitorPlot_->loadCsv(path)) {
        if (residLog_)
            residLog_->setPlainText(QString::fromUtf8("无法读取: ") + path);
        return;
    }
    if (monitorYCombo_) {
        const QSignalBlocker b(monitorYCombo_);
        monitorYCombo_->clear();
        const auto names = monitorPlot_->columnNames();
        for (int i = 0; i < names.size(); ++i)
            monitorYCombo_->addItem(names[i], i);
        monitorYCombo_->setCurrentIndex(monitorPlot_->yColumn());
    }
    if (residLog_)
        residLog_->setPlainText(monitorPlot_->recentRowsText(14).join('\n'));
    // Avoid log spam: only note when path or row count changes.
    static QString lastMonPath;
    static int lastMonRows = -1;
    const int rows = monitorPlot_->rowCount();
    if (path != lastMonPath || rows != lastMonRows) {
        lastMonPath = path;
        lastMonRows = rows;
        appendLog(QString::fromUtf8("已加载监控: ") + path +
                  QString::fromUtf8("（%1 行）").arg(rows));
        if (rows < 2)
            appendLog(QString::fromUtf8(
                "提示：采样点不足，监控曲线画不出。短跑请重新「开始计算」以生成密采样。"
                "粒子结果仍可在后处理查看。"));
    }
    // Mirror monitor CSV into the time-step table only when idle.
    // While solving, live stdout is authoritative — old CSV would look like "stuck on NC/F0".
    if (!(solver_ && solver_->isRunning()) && stepHistoryTable_ &&
        path.contains(QLatin1String("monitor"), Qt::CaseInsensitive) &&
        monitorPlot_->rowCount() > 0 &&
        stepHistoryTable_->rowCount() < monitorPlot_->rowCount()) {
        const auto names = monitorPlot_->columnNames();
        const int iT = names.indexOf(QLatin1String("physical_time_s"));
        const int iN = names.indexOf(QLatin1String("advection_step"));
        const int iU = names.indexOf(QLatin1String("U_max"));
        if (iT >= 0) {
            clearStepHistory();
            // Reconstruct from CSV via re-read for simplicity.
            QFile f(path);
            if (f.open(QIODevice::ReadOnly | QIODevice::Text)) {
                QTextStream in(&f);
                const QString header = in.readLine();
                Q_UNUSED(header);
                while (!in.atEnd()) {
                    const QString line = in.readLine().trimmed();
                    if (line.isEmpty())
                        continue;
                    const QStringList p = line.split(',');
                    const QString phys = (iT < p.size()) ? p[iT].trimmed() : QString();
                    const QString step = (iN >= 0 && iN < p.size()) ? p[iN].trimmed() : QString();
                    const QString umax = (iU >= 0 && iU < p.size()) ? (QStringLiteral("U_max=") + p[iU].trimmed())
                                                                   : QString();
                    appendStepHistoryRow(phys, step, umax);
                }
            }
        }
    }
}

void MainWindow::onMonitorYColumnChanged(int index) {
    if (!monitorPlot_ || !monitorYCombo_ || index < 0)
        return;
    const int y = monitorYCombo_->itemData(index).toInt();
    monitorPlot_->setAxes(monitorPlot_->xColumn(), y);
}

void MainWindow::placeVtkInHost(QWidget *host) {
    if (!vtkView_ || !host)
        return;
    if (vtkView_->parentWidget() == host) {
        vtkView_->show();
        return;
    }
    if (QWidget *oldParent = vtkView_->parentWidget()) {
        if (QLayout *lay = oldParent->layout())
            lay->removeWidget(vtkView_);
    }
    if (auto *lay = qobject_cast<QVBoxLayout *>(host->layout()))
        lay->addWidget(vtkView_, 1);
    else
        vtkView_->setParent(host);
    vtkView_->show();
}

void MainWindow::onWorkflowPageChanged(int index) {
    if (index == 0) {
        placeVtkInHost(preViewHost_);
        showPreprocessView(preViewTabBar_ ? preViewTabBar_->currentIndex() : 0);
    } else if (index == 1) {
        placeVtkInHost(runViewHost_);
        if (vtkView_) {
            vtkView_->showParticlesOnly();
            vtkView_->focusCameraOnParticles();
        }
    } else if (index == 2) {
        placeVtkInHost(postViewHost_);
        if (vtkView_) {
            vtkView_->showParticlesOnly();
            vtkView_->focusCameraOnParticles();
        }
        refreshResultsList();
    }
}

void MainWindow::showPreprocessView(int mode) {
    if (!vtkView_)
        return;
    placeVtkInHost(preViewHost_);
    if (mode <= 0) {
        // Geometry tab: emphasize STL; keep any already-visible particles.
        vtkView_->showGeometryOnly();
        updateParametricCruciblePreview();
    } else {
        // Particles tab: glass-domain STL and the melt cylinder stay off.
        // Re-check an assembly row in the list if that shell should come back.
        vtkView_->showParticlesOnly();
    }
}

void MainWindow::updateParametricCruciblePreview() {
    if (!vtkView_ || !paramPanel_)
        return;
    // Always show a translucent melt cylinder for the current inner diameter so
    // editing the spinbox gives immediate visual feedback. STL crucible mesh is
    // display-only and is not regenerated from this diameter.
    const double radius = 0.5 * paramPanel_->crucibleDiameterMeters();
    const double height = paramPanel_->meltHeightMeters();
    const double bottom = paramPanel_->crucibleInnerBottomMeters();
    const bool show = radius > 0.0 && height > 0.0;
    vtkView_->setParametricCruciblePreview(radius, height, bottom, show);
}

void MainWindow::updatePaddleHeightPreview() {
    if (!vtkView_ || !paramPanel_ || !project_)
        return;
    const bool stirring = project_->stirringEnabled;
    vtkView_->setPaddleLowestPointPreview(paramPanel_->paddleZMinMeters(), stirring);
}

void MainWindow::appendRunEvent(const QJsonObject &event) {
    if (!project_)
        return;
    const QString outDir = runOutputDir();
    QDir().mkpath(outDir);
    const QString eventsPath = outDir + "/events.ndjson";
    QFile ev(eventsPath);
    if (!ev.open(QIODevice::WriteOnly | QIODevice::Append | QIODevice::Text))
        return;
    QJsonObject e = event;
    if (!e.contains("ts"))
        e.insert("ts", QDateTime::currentDateTime().toString(Qt::ISODate));
    ev.write(QJsonDocument(e).toJson(QJsonDocument::Compact));
    ev.write("\n");
}

void MainWindow::writeResultsIndex(int exitCode, bool cancelled) {
    if (!project_)
        return;
    const QString outDir = runOutputDir();
    QDir().mkpath(outDir);

    QString status = QStringLiteral("completed");
    if (cancelled)
        status = QStringLiteral("cancelled");
    else if (exitCode != 0)
        status = QStringLiteral("failed");

    QJsonArray frames;
    auto isDomainOnly = [](const QString &name) {
        return name.contains("ShapeSPH", Qt::CaseInsensitive) ||
               name.contains("SystemDomain", Qt::CaseInsensitive);
    };
    QStringList search = resultSearchDirs();
    if (!search.contains(outDir))
        search.prepend(outDir);
    QSet<QString> seen;
    for (const auto &dirPath : search) {
        QDir dir(dirPath);
        if (!dir.exists())
            continue;
        const auto infos = dir.entryInfoList({"*.vtp"}, QDir::Files, QDir::Time);
        for (const auto &fi : infos) {
            if (isDomainOnly(fi.fileName()))
                continue;
            const QString abs = fi.absoluteFilePath();
            if (seen.contains(abs))
                continue;
            seen.insert(abs);
            QJsonObject fr;
            fr.insert("path", abs);
            fr.insert("name", fi.fileName());
            fr.insert("mtime", fi.lastModified().toString(Qt::ISODate));
            fr.insert("bytes", static_cast<qint64>(fi.size()));
            frames.append(fr);
            if (frames.size() >= 200)
                break;
        }
        if (frames.size() >= 200)
            break;
    }

    QJsonObject idx;
    idx.insert("schema_version", 1);
    idx.insert("status", status);
    idx.insert("exit_code", exitCode);
    idx.insert("cancelled", cancelled);
    idx.insert("stage", lastStage_);
    idx.insert("case", project_->displayName);
    idx.insert("case_path", project_->path);
    idx.insert("stirring", project_->stirringEnabled);
    idx.insert("device", deviceComboTop_ ? deviceComboTop_->currentData().toString()
                                         : QStringLiteral("cpu"));
    idx.insert("exe", lastStage_ == "relax" ? project_->relaxExe : resolveRunExe());
    idx.insert("out_dir", outDir);
    idx.insert("written_at", QDateTime::currentDateTime().toString(Qt::ISODate));
    if (solveWallTimer_.isValid())
        idx.insert("wall_time_s", solveWallTimer_.elapsed() / 1000.0);
    if (paramPanel_) {
        idx.insert("end_time_s", paramPanel_->endTimeSeconds());
        idx.insert("heating_enabled", paramPanel_->heatingEnabled());
        if (paramPanel_->heatingEnabled())
            idx.insert("absorbed_power_w", paramPanel_->absorbedPowerWatts());
        idx.insert("crucible_diameter_m", paramPanel_->crucibleDiameterMeters());
        idx.insert("melt_height_m", paramPanel_->meltHeightMeters());
    }
    idx.insert("frame_count", frames.size());
    idx.insert("frames", frames);

    const QString indexPath = outDir + "/result-index.json";
    QFile f(indexPath);
    if (!f.open(QIODevice::WriteOnly | QIODevice::Truncate)) {
        appendLog(QString::fromUtf8("无法写入结果索引: ") + indexPath);
        return;
    }
    f.write(QJsonDocument(idx).toJson(QJsonDocument::Indented));
    f.close();
    appendLog(QString::fromUtf8("已写结果索引: %1（status=%2，帧=%3）")
                  .arg(indexPath, status)
                  .arg(frames.size()));

    QJsonObject e;
    e.insert("event", cancelled ? "cancelled" : (exitCode == 0 ? "finished" : "failed"));
    e.insert("stage", lastStage_);
    e.insert("exit_code", exitCode);
    e.insert("wall_time_s", solveWallTimer_.isValid() ? solveWallTimer_.elapsed() / 1000.0 : 0.0);
    appendRunEvent(e);
}

void MainWindow::setBusy(bool busy) {
    if (exampleCombo_)
        exampleCombo_->setEnabled(!busy);
    if (deviceComboTop_)
        deviceComboTop_->setEnabled(!busy);
    if (btnRelax_)
        btnRelax_->setEnabled(!busy);
    if (btnRun_)
        btnRun_->setEnabled(!busy);
    if (btnStop_)
        btnStop_->setEnabled(busy);
    if (btnImportStl_)
        btnImportStl_->setEnabled(!busy);
    if (relaxBodyBox_)
        relaxBodyBox_->setEnabled(!busy && project_.has_value());
    if (paramPanel_)
        paramPanel_->setEnabled(!busy);
    if (busy) {
        if (workflowTabs_)
            workflowTabs_->setCurrentIndex(1); // 计算
        focusMonitorLog();
        if (wallClockTimer_)
            wallClockTimer_->start();
    } else if (wallClockTimer_) {
        wallClockTimer_->stop();
    }
}

void MainWindow::focusMonitorLog() {
    if (workflowTabs_)
        workflowTabs_->setCurrentIndex(1);
    placeVtkInHost(runViewHost_);
    if (monitorTabs_ && log_)
        monitorTabs_->setCurrentWidget(log_);
}

void MainWindow::tickWallClock() {
    if (!solveWallTimer_.isValid() || !monitorWall_)
        return;
    if (!(solver_ && solver_->isRunning()))
        return;
    monitorWall_->setText(
        QString::fromUtf8("已用时 %1 s").arg(solveWallTimer_.elapsed() / 1000.0, 0, 'f', 1));
    // Wall clock is local; phys/step/dt come from solver stdout. Hint while waiting.
    if (monitorStep_ && monitorStep_->text().contains(QString::fromUtf8("—"))) {
        statusBar()->showMessage(
            QString::fromUtf8("求解运行中：已用时在走；步数/物理时间等求解器刷出进度行（见「日志」）…"),
            800);
    }
    // Refresh monitor file list for the「监控」tab; do not overwrite live time-step rows from stale CSV.
    static qint64 lastMonRefreshMs = 0;
    const qint64 now = QDateTime::currentMSecsSinceEpoch();
    if (now - lastMonRefreshMs >= 2000) {
        lastMonRefreshMs = now;
        refreshMonitorCsv();
        if (residLog_ && monitorPlot_ && monitorPlot_->hasLiveSeries())
            residLog_->setPlainText(monitorPlot_->recentRowsText(14).join('\n'));
    }
}

void MainWindow::updateActionButtonLabels() {
    const double t = paramPanel_ ? paramPanel_->endTimeSeconds() : 0.0;
    if (btnRelax_) {
        const bool paddleDirty =
            project_ && project_->stirringEnabled && paramPanel_ && lastRelaxedPaddleZValid_ &&
            qAbs(paramPanel_->paddleZMinMeters() - lastRelaxedPaddleZM_) > 5.0e-5;
        btnRelax_->setText(paddleDirty ? QString::fromUtf8("生成粒子（桨高度已改）")
                                       : QString::fromUtf8("生成粒子"));
    }
    if (btnRun_) {
        if (t > 0.0)
            btnRun_->setText(QString::fromUtf8("开始计算（%1 s）").arg(t, 0, 'g', 4));
        else
            btnRun_->setText(QString::fromUtf8("开始计算"));
    }
    updateMonitorIdle();
}

void MainWindow::updateMonitorIdle() {
    if (solver_ && solver_->isRunning())
        return;
    if (monitorPhysTime_)
        monitorPhysTime_->setText(QString::fromUtf8("t —"));
    if (monitorStep_)
        monitorStep_->setText(QString::fromUtf8("N —"));
    if (monitorDt_)
        monitorDt_->setText(QString::fromUtf8("dt —"));
    if (monitorSolidDt_) {
        const bool stir = project_ && project_->stirringEnabled;
        monitorSolidDt_->setVisible(stir);
        monitorSolidDt_->setText(QString::fromUtf8("solid_sub —"));
    }
    if (monitorUmax_)
        monitorUmax_->setText(QString::fromUtf8("U_max —"));
    if (monitorWall_)
        monitorWall_->setText(QString::fromUtf8("wall —"));
    setStepLiveStatus(QString::fromUtf8("（空闲）"));
}

void MainWindow::configureStepHistoryColumns() {
    if (!stepHistoryTable_)
        return;
    const bool stir = project_ && project_->stirringEnabled;
    const bool relax = lastStage_ == QLatin1String("relax");
    QStringList headers;
    if (relax) {
        headers = {QString::fromUtf8("#"), QString::fromUtf8("t"), QString::fromUtf8("step"),
                   QString::fromUtf8("dt_relax"), QString::fromUtf8("—"), QString::fromUtf8("—"),
                   QString::fromUtf8("wall")};
    } else if (stir) {
        headers = {QString::fromUtf8("#"), QString::fromUtf8("t"), QString::fromUtf8("adv"),
                   QString::fromUtf8("dt"), QString::fromUtf8("solid_sub"), QString::fromUtf8("U_max"),
                   QString::fromUtf8("tip/T"), QString::fromUtf8("wall")};
    } else {
        headers = {QString::fromUtf8("#"), QString::fromUtf8("t"), QString::fromUtf8("N"),
                   QString::fromUtf8("U_max"), QString::fromUtf8("T_mean"), QString::fromUtf8("dT"),
                   QString::fromUtf8("wall")};
    }
    stepHistoryTable_->setColumnCount(headers.size());
    stepHistoryTable_->setHorizontalHeaderLabels(headers);
    if (monitorSolidDt_)
        monitorSolidDt_->setVisible(stir && !relax);
}

void MainWindow::setStepLiveStatus(const QString &text) {
    if (stepLiveLine_)
        stepLiveLine_->setText(text);
}

void MainWindow::clearStepHistory() {
    lastStepHistoryPhys_ = -1.0;
    lastAdvStep_ = -1;
    configureStepHistoryColumns();
    if (stepHistoryTable_)
        stepHistoryTable_->setRowCount(0);
    setStepLiveStatus(QString::fromUtf8("（等待求解器进度行…）"));
}

void MainWindow::appendStepHistoryRow(const QStringList &cols) {
    if (!stepHistoryTable_)
        return;
    const int nDataCols = stepHistoryTable_->columnCount() - 1; // exclude '#'
    if (nDataCols <= 0)
        return;
    // Live path already gates by adv/N; still track last t for idle CSV mirror callers.
    if (!cols.isEmpty()) {
        bool ok = false;
        const double t = cols.first().toDouble(&ok);
        if (ok)
            lastStepHistoryPhys_ = t;
    }
    const int row = stepHistoryTable_->rowCount();
    stepHistoryTable_->insertRow(row);
    auto *c0 = new QTableWidgetItem(QString::number(row + 1));
    c0->setFlags(c0->flags() & ~Qt::ItemIsEditable);
    stepHistoryTable_->setItem(row, 0, c0);
    for (int i = 0; i < nDataCols; ++i) {
        const QString v = (i < cols.size() && !cols[i].isEmpty()) ? cols[i] : QString::fromUtf8("—");
        auto *c = new QTableWidgetItem(v);
        c->setFlags(c->flags() & ~Qt::ItemIsEditable);
        stepHistoryTable_->setItem(row, i + 1, c);
    }
    stepHistoryTable_->scrollToBottom();
}

void MainWindow::appendStepHistoryRow(const QString &physTime, const QString &step, const QString &umaxOrDt,
                                      const QString &note) {
    // Legacy CSV mirror path → map into current column layout.
    const bool stir = project_ && project_->stirringEnabled;
    if (stir) {
        appendStepHistoryRow({physTime, step, QString::fromUtf8("—"), QString::fromUtf8("—"),
                              umaxOrDt.isEmpty() ? note : umaxOrDt, QString::fromUtf8("—"),
                              solveWallTimer_.isValid()
                                  ? QString::number(solveWallTimer_.elapsed() / 1000.0, 'f', 1)
                                  : QString::fromUtf8("—")});
    } else {
        appendStepHistoryRow({physTime, step, umaxOrDt.isEmpty() ? note : umaxOrDt, QString::fromUtf8("—"),
                              QString::fromUtf8("—"),
                              solveWallTimer_.isValid()
                                  ? QString::number(solveWallTimer_.elapsed() / 1000.0, 'f', 1)
                                  : QString::fromUtf8("—")});
    }
}

void MainWindow::rebuildRelaxBodyOptions() {
    const bool have = project_.has_value();
    const bool stir = have && project_->stirringEnabled;
    if (relaxBodyBox_)
        relaxBodyBox_->setEnabled(have);
    if (relaxRotorCheck_)
        relaxRotorCheck_->setVisible(stir);
    if (relaxWallCheck_)
        relaxWallCheck_->setVisible(stir);
    if (relaxMeltCheck_) {
        relaxMeltCheck_->setVisible(true);
        relaxMeltCheck_->setText(stir ? QString::fromUtf8("熔体粒子 GlassBody（参数化液腔，非壳体）")
                                      : QString::fromUtf8("熔体粒子 GlassBody（NC 固定生成）"));
        // NC program always builds GlassBody; keep checked and enabled as info+intent.
        relaxMeltCheck_->setEnabled(stir || !have);
        if (!stir && have)
            relaxMeltCheck_->setChecked(true);
    }
    if (relaxNote_) {
        if (!have) {
            relaxNote_->setText(QString::fromUtf8("请先选择工况。"));
        } else if (stir) {
            relaxNote_->setText(QString::fromUtf8(
                "搅拌 relax 可选 glass/rotor/wall。"
                "坩埚玻璃壳体、线圈、冷却管、热电偶 STL 只做装配展示，不参与 relax。"));
        } else {
            relaxNote_->setText(QString::fromUtf8(
                "自然对流 relax 只生成熔体 GlassBody（参数化液腔）。"
                "坩埚壳体等 STL 仅展示，不参与 relax。"));
        }
    }
    updateBodiesHint();
}

void MainWindow::updateBodiesHint() {
    if (!bodiesHint_)
        return;
    if (!project_) {
        bodiesHint_->setText(QString::fromUtf8("将生成粒子：—"));
        return;
    }
    if (!project_->stirringEnabled) {
        bodiesHint_->setText(QString::fromUtf8("将生成粒子：NC → GlassBody（熔体）"));
        return;
    }
    const QString csv = selectedBodiesCsv();
    bodiesHint_->setText(csv.isEmpty()
                             ? QString::fromUtf8("将生成粒子：未选择（请至少勾选熔体/桨/壁面之一）")
                             : QString::fromUtf8("将生成粒子：--bodies=%1").arg(csv));
}

QString MainWindow::selectedBodiesCsv() const {
    if (!project_ || !project_->stirringEnabled)
        return {}; // NC has no --bodies=
    QStringList bodies;
    if (relaxMeltCheck_ && relaxMeltCheck_->isChecked())
        bodies << "glass";
    if (relaxRotorCheck_ && relaxRotorCheck_->isChecked())
        bodies << "rotor";
    if (relaxWallCheck_ && relaxWallCheck_->isChecked())
        bodies << "wall";
    if (bodies.size() == 3)
        return "all";
    return bodies.join(',');
}

void MainWindow::openCase() {
    const auto path = QFileDialog::getOpenFileName(this, QString::fromUtf8("打开 case.json"), examplesRoot_, "JSON (*.json)");
    if (path.isEmpty())
        return;
    auto c = CaseProject::loadFromFile(path, defaultBuildRoot_);
    if (!c) {
        QMessageBox::warning(this, QString::fromUtf8("打开失败"), QString::fromUtf8("无法解析 case.json"));
        return;
    }
    project_ = *c;
    if (validationCombo_) {
        const QSignalBlocker b(validationCombo_);
        int want = 0;
        if (c->isValidation && !c->validationFolder.isEmpty()) {
            const int i = validationCombo_->findData(c->validationFolder);
            want = i >= 0 ? i : 0;
        }
        validationCombo_->setCurrentIndex(want);
    }
    rebuildRelaxBodyOptions();
    syncValidationUiLocked();
    refreshInfo();
}

void MainWindow::onExampleChanged(int index) {
    if (!exampleCombo_ || index < 0)
        return;
    if (validationCombo_ && validationCombo_->currentIndex() > 0) {
        // 专项算例优先；切主工况时清专项选择
        const QSignalBlocker b(validationCombo_);
        validationCombo_->setCurrentIndex(0);
    }
    const QString name = exampleCombo_->itemData(index).toString();
    if (name.isEmpty()) {
        project_.reset();
        if (vtkView_)
            vtkView_->clearView();
        rebuildRelaxBodyOptions();
        syncValidationUiLocked();
        statusBar()->showMessage(QString::fromUtf8("请选择工况"));
        return;
    }
    const auto path = examplesRoot_ + "/" + name + "/case.json";
    auto c = CaseProject::loadFromFile(path, defaultBuildRoot_);
    if (!c) {
        appendLog(QString::fromUtf8("无法加载 ") + path);
        return;
    }
    project_ = *c;
    rebuildRelaxBodyOptions();
    syncValidationUiLocked();
    refreshInfo();
    clearStepHistory();
    updateMonitorIdle();
}

void MainWindow::onValidationChanged(int index) {
    if (!validationCombo_ || index < 0)
        return;
    const QString id = validationCombo_->itemData(index).toString();
    if (id.isEmpty()) {
        // Fall back to main 工况 selection
        if (exampleCombo_ && exampleCombo_->currentIndex() > 0)
            onExampleChanged(exampleCombo_->currentIndex());
        else {
            project_.reset();
            syncValidationUiLocked();
            statusBar()->showMessage(QString::fromUtf8("请选择工况或专项算例"));
        }
        return;
    }
    if (exampleCombo_) {
        const QSignalBlocker b(exampleCombo_);
        exampleCombo_->setCurrentIndex(0);
    }
    loadValidationExample(id);
}

void MainWindow::loadValidationExample(const QString &folderId) {
    const QString path =
        examplesRoot_ + QStringLiteral("/validation/") + folderId + QStringLiteral("/case.json");
    auto c = CaseProject::loadFromFile(path, defaultBuildRoot_);
    if (!c) {
        QMessageBox::warning(this, QString::fromUtf8("打开失败"),
                             QString::fromUtf8("找不到专项算例：\n") + path);
        return;
    }
    project_ = *c;
    rebuildRelaxBodyOptions();
    syncValidationUiLocked();
    refreshInfo();
    clearStepHistory();
    updateMonitorIdle();
    appendLog(QString::fromUtf8("已加载专项算例：") + project_->displayName + " (" + folderId + ")");
}

bool MainWindow::isValidationProject() const {
    return project_ && project_->isValidation;
}

QString MainWindow::formatProbeTemperatureSummary(const QString &runDir) const {
    if (runDir.isEmpty())
        return {};
    const QStringList searchDirs = {
        runDir,
        QDir(runDir).filePath(QStringLiteral("solver_out")),
        QDir(runDir).filePath(QStringLiteral("output")),
    };
    for (const QString &dir : searchDirs) {
        const QString jsonPath = QDir(dir).filePath(QStringLiteral("probe_temperature_summary.json"));
        const QString txtPath = QDir(dir).filePath(QStringLiteral("probe_temperature_summary.txt"));
        if (QFileInfo::exists(jsonPath)) {
            QFile f(jsonPath);
            if (f.open(QIODevice::ReadOnly)) {
                const auto o = QJsonDocument::fromJson(f.readAll()).object();
                const QString display = o.value(QStringLiteral("display_text_zh")).toString();
                if (!display.trimmed().isEmpty())
                    return display.trimmed();
                const auto arr = o.value(QStringLiteral("probes")).toArray();
                if (!arr.isEmpty()) {
                    const double t_end = o.value(QStringLiteral("t_end_s")).toDouble();
                    QStringList lines;
                    lines << QString::fromUtf8("测点温度（末时刻 t≈%1 s）").arg(t_end, 0, 'f', 3);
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
                            line += QString::fromUtf8("  （甲方参考 %1 °C，相对误差 %2%）")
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
        const QString csvPath = QDir(dir).filePath(QStringLiteral("probes_timeseries.csv"));
        if (!QFileInfo::exists(csvPath))
            continue;
        QFile f(csvPath);
        if (!f.open(QIODevice::ReadOnly | QIODevice::Text))
            continue;
        const QString header = QString::fromUtf8(f.readLine()).trimmed();
        const QStringList hcols = header.split(QLatin1Char(','));
        const int i_time = hcols.indexOf(QStringLiteral("time_s"));
        const int i_id = hcols.indexOf(QStringLiteral("probe_id"));
        int i_tc = hcols.indexOf(QStringLiteral("T_C"));
        const int i_tk = hcols.indexOf(QStringLiteral("T_K"));
        if (i_time < 0 || i_id < 0)
            continue;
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
            if (cols.size() <= std::max(i_time, i_id))
                continue;
            const QString id = cols.at(i_id);
            if (!want.contains(id))
                continue;
            bool ok_t = false, ok_v = false;
            const double t = cols.at(i_time).toDouble(&ok_t);
            double tc = 0.0;
            if (i_tc >= 0 && cols.size() > i_tc)
                tc = cols.at(i_tc).toDouble(&ok_v);
            else if (i_tk >= 0 && cols.size() > i_tk) {
                tc = cols.at(i_tk).toDouble(&ok_v);
                if (ok_v)
                    tc -= 273.15;
            }
            if (!ok_t || !ok_v)
                continue;
            last[id] = LastSample{t, tc, true};
        }
        if (last.isEmpty())
            continue;
        const QMap<QString, QString> labels = {
            {QStringLiteral("doc249_axis_depth_02cm"), QString::fromUtf8("轴线 · 液面下 2 cm")},
            {QStringLiteral("doc249_axis_depth_07cm"), QString::fromUtf8("轴线 · 液面下 7 cm")},
            {QStringLiteral("doc249_axis_depth_12cm"), QString::fromUtf8("轴线 · 液面下 12 cm")},
            {QStringLiteral("client_midradius_probe"), QString::fromUtf8("半径中间测点 · 液面下 12 cm")},
        };
        const QMap<QString, double> targets = {{QStringLiteral("doc249_axis_depth_02cm"), 817.54},
                                               {QStringLiteral("doc249_axis_depth_07cm"), 1068.82},
                                               {QStringLiteral("doc249_axis_depth_12cm"), 980.66}};
        double t_end = 0.0;
        for (const auto &id : want)
            if (last.value(id).ok)
                t_end = std::max(t_end, last.value(id).t);
        QStringList lines;
        lines << QString::fromUtf8("测点温度（末时刻 t≈%1 s）").arg(t_end, 0, 'f', 3);
        lines << QStringLiteral("------------------------------");
        for (const auto &id : want) {
            const auto s = last.value(id);
            if (!s.ok)
                continue;
            QString line = QStringLiteral("%1: %2 °C").arg(labels.value(id, id)).arg(s.tc, 0, 'f', 2);
            if (targets.contains(id)) {
                const double tgt = targets.value(id);
                const double err = 100.0 * std::abs(s.tc - tgt) / std::max(std::abs(tgt), 1e-9);
                line += QString::fromUtf8("  （甲方参考 %1 °C，相对误差 %2%）")
                            .arg(tgt, 0, 'f', 2)
                            .arg(err, 0, 'f', 2);
            }
            lines << line;
        }
        return lines.join(QLatin1Char('\n'));
    }
    return {};
}

QString MainWindow::coldcrucibleSolverPath() const {
    const QString env = qEnvironmentVariable("OPHELIE_SOLVER");
    if (!env.isEmpty() && QFileInfo::exists(env))
        return env;
    const QString appDir = QCoreApplication::applicationDirPath();
    const QStringList cands = {
        QDir(appDir).absoluteFilePath("../bin/coldcrucible-solver.bat"),
        QDir(appDir).absoluteFilePath("coldcrucible-solver.bat"),
        QDir(examplesRoot_).absoluteFilePath("../bin/coldcrucible-solver.bat"),
        QStringLiteral("D:/SPHinXsys-Github/SPHinXsys-source/docs/ophelie/software/windows/bin/coldcrucible-solver.bat"),
    };
    for (const auto &c : cands) {
        if (QFileInfo::exists(c))
            return QDir::cleanPath(c);
    }
    return {};
}

QStringList MainWindow::runsSearchRoots() const {
    QStringList roots;
    roots << QDir(defaultBuildRoot_).filePath(QStringLiteral("windows_runs"));
    if (project_) {
        const QString caseDir = QFileInfo(project_->path).absolutePath();
        roots << QDir(caseDir).filePath(QStringLiteral("runs"));
        roots << QDir(caseDir).filePath(QStringLiteral("../runs"));
    }
    roots << QDir(examplesRoot_).filePath(QStringLiteral("../runs"));
    roots << QDir(repoRoot_).filePath(QStringLiteral("runs"));
    QStringList uniq;
    for (const auto &r : roots) {
        const QString c = QDir::cleanPath(r);
        if (!c.isEmpty() && !uniq.contains(c))
            uniq << c;
    }
    return uniq;
}

bool MainWindow::stageRestartFilesForStep(int step, const QString &destRestartDir, QString *error) const {
    if (step <= 0)
        return true;
    const QString name = QStringLiteral("Restart_%1.xml").arg(step, 10, 10, QLatin1Char('0'));
    QString found;
    for (const QString &root : runsSearchRoots()) {
        QDir rootDir(root);
        if (!rootDir.exists())
            continue;
        const auto runDirs = rootDir.entryList(QDir::Dirs | QDir::NoDotAndDotDot, QDir::Name | QDir::Reversed);
        QStringList search;
        search << rootDir.filePath(name);
        for (const QString &runId : runDirs) {
            search << rootDir.filePath(runId + QStringLiteral("/restart/") + name);
            search << rootDir.filePath(runId + QStringLiteral("/solver_out/restart/") + name);
        }
        // Also search solver cwd restart/ next to NC exe
        if (project_) {
            search << QDir(workingDirForExe(project_->runExe)).filePath(QStringLiteral("restart/") + name);
            if (!project_->runExeRigid.isEmpty())
                search << QDir(workingDirForExe(project_->runExeRigid)).filePath(QStringLiteral("restart/") + name);
        }
        for (const QString &p : search) {
            if (QFileInfo::exists(p)) {
                found = p;
                break;
            }
        }
        if (!found.isEmpty())
            break;
    }
    if (found.isEmpty()) {
        if (error) {
            *error = QString::fromUtf8(
                         "续算步号 restart_step=%1，但找不到 %2。\n"
                         "请先勾选「写入断点」并跑到物理 t≥断点间隔，或点「选择已有断点」。")
                         .arg(step)
                         .arg(name);
        }
        return false;
    }
    QDir().mkpath(destRestartDir);
    const QString dest = QDir(destRestartDir).filePath(name);
    QFile::remove(dest);
    if (!QFile::copy(found, dest)) {
        if (error)
            *error = QString::fromUtf8("无法复制断点：\n%1\n→\n%2").arg(found, dest);
        return false;
    }
    // Sidecar JSON if present beside Restart xml
    const QDir srcDir(QFileInfo(found).absolutePath());
    const auto sides = srcDir.entryList({QStringLiteral("*") + QString::number(step) + QStringLiteral("*")},
                                        QDir::Files);
    for (const auto &fn : sides) {
        if (fn == name)
            continue;
        const QString s = srcDir.filePath(fn);
        const QString d = QDir(destRestartDir).filePath(fn);
        QFile::remove(d);
        QFile::copy(s, d);
    }
    return true;
}

void MainWindow::openSecondaryDevDialog() {
    const QString solver = coldcrucibleSolverPath();
    if (solver.isEmpty()) {
        QMessageBox::warning(this, QString::fromUtf8("二次开发"),
                             QString::fromUtf8("未找到 coldcrucible-solver.bat。\n"
                                               "请确认 docs/ophelie/software/windows/bin/ 存在，"
                                               "或设置 OPHELIE_SOLVER。"));
        return;
    }
    // Ensure rebuild targets OPHELIE_BUILD + repo slots for export/import
    qputenv("OPHELIE_BUILD", defaultBuildRoot_.toUtf8());
    qputenv("OPHELIE_BUILD_ROOT", defaultBuildRoot_.toUtf8());
    if (!repoRoot_.isEmpty() && QDir(repoRoot_ + "/tests").exists())
        qputenv("OPHELIE_REPO_ROOT", repoRoot_.toUtf8());
    const QString linuxSrc =
        QDir::cleanPath(QDir(examplesRoot_).absoluteFilePath("../../linux_src"));
    if (QDir(linuxSrc + "/coldcrucible_solver").exists())
        qputenv("OPHELIE_LINUX_SRC", linuxSrc.toUtf8());
    SecondaryDevDialog dlg(solver, this);
    dlg.exec();
}

void MainWindow::pickExistingCheckpoint() {
    if (!project_) {
        QMessageBox::information(this, QString::fromUtf8("选择断点"),
                                 QString::fromUtf8("请先打开项目 / case.json。"));
        return;
    }
    struct Row {
        qint64 step = 0;
        double t = -1.0;
        QString runId;
        QString path;
    };
    QList<Row> rows;
    const QRegularExpression re(QStringLiteral("^Restart_(\\d+)\\.xml$"));
    for (const QString &root : runsSearchRoots()) {
        QDir rootDir(root);
        if (!rootDir.exists())
            continue;
        // Flat files in root
        for (const QString &fn : rootDir.entryList({QStringLiteral("Restart_*.xml")}, QDir::Files)) {
            const auto m = re.match(fn);
            if (!m.hasMatch())
                continue;
            Row r;
            r.step = m.captured(1).toLongLong();
            r.runId = QStringLiteral("(root)");
            r.path = rootDir.filePath(fn);
            rows.push_back(r);
        }
        const auto runDirs = rootDir.entryList(QDir::Dirs | QDir::NoDotAndDotDot, QDir::Name | QDir::Reversed);
        for (const QString &runId : runDirs) {
            const QStringList ckptDirs = {
                rootDir.filePath(runId + QStringLiteral("/restart")),
                rootDir.filePath(runId + QStringLiteral("/solver_out/restart")),
            };
            for (const QString &ckptDir : ckptDirs) {
                QDir d(ckptDir);
                if (!d.exists())
                    continue;
                for (const QString &fn : d.entryList({QStringLiteral("Restart_*.xml")}, QDir::Files, QDir::Name)) {
                    const auto m = re.match(fn);
                    if (!m.hasMatch())
                        continue;
                    Row r;
                    r.step = m.captured(1).toLongLong();
                    r.runId = runId;
                    r.path = d.filePath(fn);
                    QFile f(r.path);
                    if (f.open(QIODevice::ReadOnly)) {
                        const QByteArray head = f.read(4096);
                        const QRegularExpression tre(QStringLiteral("restart_time\\s*=\\s*\"([^\"]+)\""));
                        const auto tm = tre.match(QString::fromUtf8(head));
                        if (tm.hasMatch())
                            r.t = tm.captured(1).toDouble();
                    }
                    rows.push_back(r);
                }
            }
        }
    }
    // Also solver bin/restart
    if (project_) {
        const QStringList bins = {workingDirForExe(project_->runExe), workingDirForExe(project_->runExeRigid)};
        for (const QString &bin : bins) {
            if (bin.isEmpty())
                continue;
            QDir d(QDir(bin).filePath(QStringLiteral("restart")));
            if (!d.exists())
                continue;
            for (const QString &fn : d.entryList({QStringLiteral("Restart_*.xml")}, QDir::Files, QDir::Name)) {
                const auto m = re.match(fn);
                if (!m.hasMatch())
                    continue;
                Row r;
                r.step = m.captured(1).toLongLong();
                r.runId = QFileInfo(bin).fileName();
                r.path = d.filePath(fn);
                rows.push_back(r);
            }
        }
    }
    if (rows.isEmpty()) {
        QMessageBox::information(
            this, QString::fromUtf8("选择断点"),
            QString::fromUtf8("未找到 Restart_*.xml。\n"
                              "请先勾选「写入断点」、设好物理时间间隔并完成至少一段计算。"));
        return;
    }
    std::sort(rows.begin(), rows.end(), [](const Row &a, const Row &b) {
        if (a.step != b.step)
            return a.step > b.step;
        return a.runId > b.runId;
    });
    QDialog dlg(this);
    dlg.setWindowTitle(QString::fromUtf8("选择已有断点"));
    dlg.resize(640, 420);
    auto *vl = new QVBoxLayout(&dlg);
    vl->addWidget(new QLabel(QString::fromUtf8("按步号从新到旧。选中后确定，将填入「续算步号」。"), &dlg));
    auto *list = new QListWidget(&dlg);
    for (const Row &r : rows) {
        const QString ttxt = r.t >= 0 ? QStringLiteral("t=%1 s").arg(r.t, 0, 'g', 6) : QStringLiteral("t=?");
        auto *it = new QListWidgetItem(
            QStringLiteral("step=%1  %2  来自 %3\n%4").arg(r.step).arg(ttxt).arg(r.runId, r.path));
        it->setData(Qt::UserRole, QVariant::fromValue(r.step));
        list->addItem(it);
    }
    list->setCurrentRow(0);
    vl->addWidget(list, 1);
    auto *bb = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, &dlg);
    vl->addWidget(bb);
    connect(bb, &QDialogButtonBox::accepted, &dlg, &QDialog::accept);
    connect(bb, &QDialogButtonBox::rejected, &dlg, &QDialog::reject);
    connect(list, &QListWidget::itemDoubleClicked, &dlg, &QDialog::accept);
    if (dlg.exec() != QDialog::Accepted || !list->currentItem() || !paramPanel_)
        return;
    const qint64 step = list->currentItem()->data(Qt::UserRole).toLongLong();
    paramPanel_->setRestartStep(static_cast<int>(std::min<qint64>(step, 2000000000)));
    statusBar()->showMessage(QString::fromUtf8("已选择续算步号 step=%1").arg(step), 6000);
}

void MainWindow::syncValidationUiLocked() {
    const bool val = isValidationProject();
    if (paramPanel_)
        paramPanel_->setEnabled(!val);
    if (stirCheck_)
        stirCheck_->setEnabled(false);
    if (relaxBodyBox_)
        relaxBodyBox_->setEnabled(!val || !project_->skipPrepare);
    if (btnImportStl_)
        btnImportStl_->setEnabled(!val);
    if (relaxNote_ && val) {
        if (project_->skipPrepare)
            relaxNote_->setText(QString::fromUtf8("专项算例：可直接「开始计算」（本案跳过生成粒子）。"));
        else
            relaxNote_->setText(QString::fromUtf8(
                "专项算例：需先「生成粒子」准备 Reload（冷坩埚搅拌 EM / TEAM7 / FZG）。"));
    }
}

QString MainWindow::resolveGeometryPath(const QString &fileName) const {
    if (!project_ || fileName.isEmpty())
        return {};
    if (QFileInfo(fileName).isAbsolute() && QFileInfo::exists(fileName))
        return QDir::cleanPath(fileName);
    const QString caseDir = QFileInfo(project_->path).absolutePath();
    const QStringList roots = {
        caseDir,
        QDir(caseDir).filePath(QStringLiteral("assets")),
        project_->dataDir,
        repoRoot_ + "/" + project_->raw.value("geometry").toObject().value("data_dir_rel").toString(),
        defaultBuildRoot_ + "/" + project_->raw.value("geometry").toObject().value("data_dir_rel").toString(),
    };
    for (const auto &root : roots) {
        if (root.isEmpty())
            continue;
        const QString p = QDir::cleanPath(root + "/" + fileName);
        if (QFileInfo::exists(p))
            return p;
        // Bare filename under assets/ or data/
        const QString base = QFileInfo(fileName).fileName();
        const QString p2 = QDir::cleanPath(root + "/" + base);
        if (QFileInfo::exists(p2))
            return p2;
    }
    return {};
}

void MainWindow::syncParamsToProject() {
    if (!project_ || !paramPanel_)
        return;
    paramPanel_->applyToProject(*project_);
    if (project_->stirringEnabled) {
        const QString bodies = selectedBodiesCsv();
        if (!bodies.isEmpty()) {
            QStringList args = project_->relaxArgs;
            bool replaced = false;
            for (int i = 0; i < args.size(); ++i) {
                if (args[i].startsWith("--bodies=")) {
                    args[i] = "--bodies=" + bodies;
                    replaced = true;
                }
            }
            if (!replaced)
                args << ("--bodies=" + bodies);
            project_->relaxArgs = args;
        }
    }
}

void MainWindow::refreshInfo() {
    if (!project_)
        return;
    if (stirCheck_)
        stirCheck_->setChecked(project_->stirringEnabled);
    if (paramPanel_)
        paramPanel_->loadFromProject(*project_);
    if (deviceComboTop_ && paramPanel_) {
        const int idx = deviceComboTop_->findData(paramPanel_->syclDevice());
        if (idx >= 0)
            deviceComboTop_->setCurrentIndex(idx);
    }

    QJsonObject view = project_->raw;
    view.insert("_resolved_relax_exe", project_->relaxExe);
    view.insert("_resolved_run_exe", resolveRunExe());
    view.insert("_resolved_run_exe_isothermal", project_->runExe);
    if (!project_->runExeHeated.isEmpty())
        view.insert("_resolved_run_exe_heated", project_->runExeHeated);
    if (!project_->runExeRigid.isEmpty())
        view.insert("_resolved_run_exe_rigid", project_->runExeRigid);
    if (paramPanel_) {
        view.insert("_buoyancy_model", paramPanel_->buoyancyModel());
        view.insert("_paddle_mode", paramPanel_->paddleIsElastic() ? QStringLiteral("elastic")
                                                                   : QStringLiteral("rigid"));
        view.insert("_paddle_constitutive", paramPanel_->paddleConstitutive());
    }
    view.insert("_resolved_data_dir", project_->dataDir);
    view.insert("_build_root", project_->buildRoot);
    info_->setPlainText(QString::fromUtf8(QJsonDocument(view).toJson(QJsonDocument::Indented)));
    statusBar()->showMessage(QString::fromUtf8("已加载：") + project_->displayName);

    // Load all geometry roles into the 3D view (stacked); checklist toggles visibility.
    vtkView_->clearView();
    QJsonObject roles = project_->raw.value("geometry").toObject().value("roles").toObject();
    if (roles.isEmpty())
        roles = project_->raw.value("assembly").toObject().value("roles").toObject();
    // Prefer a stable display order close to the mockup assembly tree.
    const QStringList preferredOrder = {
        "crucible", "coil", "cooling_pipes", "thermocouple", "paddle", "paddle_solver"};
    QStringList roleKeys = preferredOrder;
    for (auto it = roles.begin(); it != roles.end(); ++it) {
        if (!roleKeys.contains(it.key()))
            roleKeys << it.key();
    }

    int loaded = 0;
    for (const auto &role : roleKeys) {
        if (!roles.contains(role))
            continue;
        const QString fileName = roles.value(role).toString();
        const QString stl = resolveGeometryPath(fileName);
        if (stl.isEmpty()) {
            appendLog(QString::fromUtf8("缺少几何 %1 → %2").arg(role, fileName));
            continue;
        }
        const QString label = role + " (" + QFileInfo(stl).fileName() + ")";
        // paddle_solver is already solver-frame metres; other roles are client CAD mm +Y-up.
        const bool cadFrame = (role != QLatin1String("paddle_solver"));
        if (vtkView_->addStl(stl, label, false, role, cadFrame)) {
            ++loaded;
            appendLog(QString::fromUtf8("自动加载: ") + label +
                      (cadFrame ? QString::fromUtf8("（已变换到求解器坐标）") : QString()));
        } else {
            appendLog(QString::fromUtf8("加载失败: ") + label);
        }
    }
    if (loaded > 0) {
        // Prefer solver paddle mesh; keep CAD reference paddle available but hidden.
        if (roles.contains("paddle") && roles.contains("paddle_solver"))
            vtkView_->setLayerVisible(QStringLiteral("role:paddle"), false);
        vtkView_->resetCamera();
        statusBar()->showMessage(QString::fromUtf8("已加载 %1 个几何；勾选决定显示").arg(loaded));
    } else {
        vtkView_->setStatusHint(QString::fromUtf8("未找到几何 STL，请点「三维：加载 STL…」多选"));
        appendLog(QString::fromUtf8("未自动加载到任何 STL"));
    }
    updateParametricCruciblePreview();
    updatePaddleHeightPreview();
    lastRelaxedPaddleZValid_ = false;
    rebuildRelaxBodyOptions();
    updateActionButtonLabels();
    refreshResultsList();
    refreshMonitorCsv();
}

void MainWindow::checkInputs() {
    if (!project_) {
        QMessageBox::warning(this, QString::fromUtf8("检查"), QString::fromUtf8("未加载项目"));
        return;
    }
    QStringList problems;
    if (!QFileInfo::exists(project_->relaxExe))
        problems << QString::fromUtf8("缺少粒子生成程序: ") + project_->relaxExe;
    const QString runExe = resolveRunExe();
    if (!QFileInfo::exists(runExe))
        problems << QString::fromUtf8("缺少求解程序: ") + runExe;
    if (!QDir(project_->dataDir).exists())
        problems << QString::fromUtf8("缺少几何目录: ") + project_->dataDir;
    if (project_->stirringEnabled && selectedBodiesCsv().isEmpty())
        problems << QString::fromUtf8("未选择生成粒子体（熔体 / 桨 / 壁面）");
    if (paramPanel_ && project_->stirringEnabled && !paramPanel_->paddleIsElastic() &&
        !paramPanel_->heatingEnabled())
        problems << QString::fromUtf8("刚体桨路径需要加热（规定体积热 / 吸收功率 > 0）");
    if (paramPanel_ && paramPanel_->heatingEnabled() && paramPanel_->absorbedPowerWatts() <= 0.0)
        problems << QString::fromUtf8("已选加热，但熔体吸收功率需大于 0");
    if (paramPanel_ && !paramPanel_->heatingEnabled() &&
        !(project_->stirringEnabled && paramPanel_ && !paramPanel_->paddleIsElastic()))
        problems << QString::fromUtf8("当前为「对照：等温无热源」。交付验收请改回「电磁加热（熔体吸收功率）」。");
    if (paramPanel_)
        problems << paramPanel_->validateGeometry();
    if (!problems.isEmpty()) {
        QMessageBox::warning(this, QString::fromUtf8("检查未通过"), problems.join('\n'));
        appendLog(problems.join('\n'));
    } else {
        const bool elasticPaddle = paramPanel_ && paramPanel_->paddleIsElastic();
        const QString heatTxt =
            (paramPanel_ && paramPanel_->heatingEnabled())
                ? (project_->stirringEnabled
                       ? (elasticPaddle
                              ? QString::fromUtf8("加热：熔体吸收 %1 kW（弹性桨 F1）")
                                    .arg(paramPanel_->absorbedPowerWatts() / 1000.0, 0, 'g', 4)
                              : QString::fromUtf8("加热：熔体吸收 %1 kW（刚体桨）")
                                    .arg(paramPanel_->absorbedPowerWatts() / 1000.0, 0, 'g', 4))
                       : QString::fromUtf8("加热：电磁冻结空间 Q，熔体吸收 %1 kW；浮力=%2")
                             .arg(paramPanel_->absorbedPowerWatts() / 1000.0, 0, 'g', 4)
                             .arg(paramPanel_->buoyancyModel()))
                : QString::fromUtf8("加热：对照等温（非交付默认）");
        const QString matTxt =
            paramPanel_
                ? QString::fromUtf8("σ=%1 S/m，μ=%2 Pa·s，内径=%3 mm")
                      .arg(paramPanel_->sigmaSiemensPerMeter(), 0, 'g', 4)
                      .arg(paramPanel_->viscosityPaS(), 0, 'g', 4)
                      .arg(paramPanel_->crucibleDiameterMeters() * 1000.0, 0, 'f', 1)
                : QString();
        const QString paddleTxt =
            (project_->stirringEnabled && paramPanel_)
                ? (elasticPaddle
                       ? QString::fromUtf8(
                             "\n弹性桨；本构=%1\n桨最低点 z=%2 mm\n桨 E=%3 GPa，ρ=%4 kg/m³")
                             .arg(paramPanel_->paddleConstitutive())
                             .arg(paramPanel_->paddleZMinMeters() * 1000.0, 0, 'f', 1)
                             .arg(paramPanel_->paddleYoungsModulusPa() / 1.0e9, 0, 'g', 4)
                             .arg(paramPanel_->paddleDensityKgM3(), 0, 'f', 0)
                       : QString::fromUtf8("\n刚体桨（规定转速）\n桨最低点 z=%1 mm")
                             .arg(paramPanel_->paddleZMinMeters() * 1000.0, 0, 'f', 1))
                : QString();
        const QString msg =
            project_->stirringEnabled
                ? QString::fromUtf8("检查通过。\n生成粒子体：%1\n模拟时长：%2 s\n%3\n%4%5\n求解程序：%6")
                      .arg(selectedBodiesCsv())
                      .arg(paramPanel_ ? paramPanel_->endTimeSeconds() : 0.0, 0, 'g', 4)
                      .arg(heatTxt)
                      .arg(matTxt)
                      .arg(paddleTxt)
                      .arg(QFileInfo(runExe).fileName())
                : QString::fromUtf8("检查通过。\n%1\n%2\n求解程序：%3")
                      .arg(heatTxt)
                      .arg(matTxt)
                      .arg(QFileInfo(runExe).fileName());
        QMessageBox::information(this, QString::fromUtf8("检查通过"), msg);
        appendLog(QString::fromUtf8("检查通过"));
    }
}

QString MainWindow::workingDirForExe(const QString &exe) const {
    return QFileInfo(exe).absolutePath();
}

QString MainWindow::resolveRunExe() const {
    if (!project_)
        return {};
    if (project_->isValidation)
        return project_->runExe;
    if (project_->stirringEnabled) {
        const bool elastic = paramPanel_ ? paramPanel_->paddleIsElastic()
                                         : (project_->mechanicsMode == QLatin1String("elastic_driven"));
        if (!elastic) {
            if (!project_->runExeRigid.isEmpty())
                return project_->runExeRigid;
            return project_->runExe;
        }
        const bool heated = paramPanel_ && paramPanel_->heatingEnabled();
        if (heated && !project_->runExeHeated.isEmpty())
            return project_->runExeHeated;
        return project_->runExe;
    }
    return project_->runExe;
}

QString MainWindow::runOutputDir() const {
    if (!project_)
        return defaultBuildRoot_ + "/windows_runs";
    if (project_->stirringEnabled) {
        const bool elastic = paramPanel_ ? paramPanel_->paddleIsElastic() : true;
        const bool heated = paramPanel_ && paramPanel_->heatingEnabled();
        QString sub = QStringLiteral("/windows_runs/desktop_F0_smoke");
        if (!elastic)
            sub = QStringLiteral("/windows_runs/desktop_rigid_heat");
        else if (heated)
            sub = QStringLiteral("/windows_runs/desktop_F1_heat");
        const QString out = defaultBuildRoot_ + sub;
        QDir().mkpath(out);
        return out;
    }
    return workingDirForExe(resolveRunExe()) + "/output";
}

QStringList MainWindow::relaxArgsForCurrent() const {
    if (!project_)
        return {};
    const QString bodies = selectedBodiesCsv();
    if (paramPanel_)
        return paramPanel_->buildRelaxArgs(project_->relaxArgs, bodies);
    return project_->relaxArgs;
}

QStringList MainWindow::runArgsForCurrent() const {
    if (!project_)
        return {};
    if (project_->isValidation)
        return project_->runArgs; // case.json argv as-is
    QStringList args = project_->runArgs;
    if (paramPanel_)
        args = paramPanel_->buildRunArgs(args);
    const QString runExe = resolveRunExe();
    const QString cwd = workingDirForExe(runExe);
    if (!project_->stirringEnabled) {
        const QString reload = defaultBuildRoot_ + "/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_nc_glass_relax/bin/reload";
        if (QDir(reload).exists())
            args << "--reload-dir=" + reload;
        args << "--summary-json=" + cwd + "/desktop_nc_run_summary.json";
        // Resolve --init-T-rz-csv to an absolute file (pack cwd cannot see repo-relative docs/).
        const QString appDir = QCoreApplication::applicationDirPath();
        const QString caseDir = QFileInfo(project_->path).absolutePath();
        for (QString &a : args) {
            if (!a.startsWith(QLatin1String("--init-T-rz-csv=")))
                continue;
            const QString raw = a.mid(QStringLiteral("--init-T-rz-csv=").size());
            if (raw.isEmpty())
                continue;
            const QString base = QFileInfo(raw).fileName();
            const QStringList cands = {
                raw,
                QDir(repoRoot_).filePath(raw),
                QDir(caseDir).filePath(raw),
                QDir(caseDir).filePath(QStringLiteral("data/") + base),
                QDir(appDir).absoluteFilePath(QStringLiteral("../share/data/") + base),
                QDir(appDir).absoluteFilePath(QStringLiteral("../") + raw),
                QStringLiteral("D:/SPHinXsys-Github/SPHinXsys-source/") + raw,
                QStringLiteral(
                    "D:/SPHinXsys-Github/SPHinXsys-source/docs/ophelie/reference/doc248_client_cases/configs/") +
                    base,
            };
            for (const QString &c : cands) {
                if (!c.isEmpty() && QFileInfo::exists(c)) {
                    a = QStringLiteral("--init-T-rz-csv=") + QDir::toNativeSeparators(QFileInfo(c).absoluteFilePath());
                    break;
                }
            }
            if (!args.contains(QLatin1String("--doc223-paper-flat-slip-top")))
                args << QStringLiteral("--doc223-paper-flat-slip-top");
        }
    } else {
        const QString reload = defaultBuildRoot_ + "/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_glass_relax/bin/reload";
        const QString out = runOutputDir();
        if (QDir(reload).exists())
            args << "--reload-dir=" + reload;
        args << "--out-dir=" + out;
        args << "--summary-json=" + out + "/summary.json";
    }
    return args;
}

QStringList MainWindow::solverEnvForCurrent() const {
    QStringList env;
    // Windows product policy: default SYCL CPU. GPU remains selectable but is never a silent fallback.
    QString device = QStringLiteral("cpu");
    if (deviceComboTop_)
        device = deviceComboTop_->currentData().toString();
    else if (paramPanel_)
        device = paramPanel_->syclDevice();
    if (device.isEmpty())
        device = QStringLiteral("cpu");
    env << ("SPHINXSYS_SYCL_DEVICE=" + device);
    env << (device == QLatin1String("gpu") ? QStringLiteral("ONEAPI_DEVICE_SELECTOR=cuda:gpu")
                                           : QStringLiteral("ONEAPI_DEVICE_SELECTOR=opencl:cpu"));
    env << QStringLiteral("OPHELIE_DEFAULT_BACKEND=") +
               (device == QLatin1String("gpu") ? QStringLiteral("nvidia_sycl_gpu") : QStringLiteral("sycl_cpu"));
    if (!project_)
        return env;
    const auto be = project_->raw.value("backend").toObject().value("env").toObject();
    for (auto it = be.begin(); it != be.end(); ++it) {
        if (it.key() == "SPHINXSYS_SYCL_DEVICE" || it.key() == "ONEAPI_DEVICE_SELECTOR" ||
            it.key() == "OPHELIE_DEFAULT_BACKEND")
            continue;
        env << (it.key() + "=" + it.value().toString());
    }
    return env;
}

void MainWindow::onSolverFinished(int code) {
    setBusy(false);
    const bool cancelled = solver_ && solver_->wasStoppedByUser();
    if (solveWallTimer_.isValid() && monitorWall_) {
        monitorWall_->setText(
            QString::fromUtf8("已用时 %1 s").arg(solveWallTimer_.elapsed() / 1000.0, 0, 'f', 1));
    }
    appendLog(QString("进程结束 exit=%1%2")
                  .arg(code)
                  .arg(cancelled ? QString::fromUtf8("（用户取消）") : QString()));
    writeResultsIndex(code, cancelled);
    if (cancelled) {
        statusBar()->showMessage(QString::fromUtf8("已停止（用户取消）"));
        appendLog(QString::fromUtf8("状态：已取消。已落盘帧仍可在「后处理」查看。"));
        if (workflowTabs_)
            workflowTabs_->setCurrentIndex(1);
        refreshResultsList();
        refreshMonitorCsv();
    } else if (code == 0 || (project_ && project_->isValidation && code == 2 && lastStage_ == "run")) {
        // Validation gate fail (exit=2) still opens 后处理 — 甲方口径，非崩溃。
        statusBar()->showMessage(code == 0 ? QString::fromUtf8("完成")
                                           : QString::fromUtf8("完成（验收门控未过）"));
        if (lastStage_ == "relax" && paramPanel_ && project_ && project_->stirringEnabled) {
            lastRelaxedPaddleZM_ = paramPanel_->paddleZMinMeters();
            lastRelaxedPaddleZValid_ = true;
            updateActionButtonLabels();
        }
        if (lastStage_ == "run")
            harvestValidationPostFrames();
        loadParticleVtpsFromOutputs();
        refreshResultsList();
        refreshMonitorCsv();
        if (workflowTabs_) {
            if (lastStage_ == "relax") {
                workflowTabs_->setCurrentIndex(0); // 前处理看粒子
                if (preViewTabBar_)
                    preViewTabBar_->setCurrentIndex(1);
                showPreprocessView(1);
            } else if (lastStage_ == "run") {
                workflowTabs_->setCurrentIndex(2); // 后处理
                placeVtkInHost(postViewHost_);
                const QString outDir = runOutputDir();
                const QString probeText = formatProbeTemperatureSummary(outDir);
                if (!probeText.isEmpty()) {
                    appendLog(probeText);
                    if (info_) {
                        const QString prev = info_->toPlainText().trimmed();
                        info_->setPlainText(prev.isEmpty() ? probeText
                                                           : (probeText + QStringLiteral("\n\n") + prev));
                    }
                    QMessageBox::information(this, QString::fromUtf8("计算完成"),
                                             QString::fromUtf8("计算已结束。\n结果目录:\n%1\n\n%2")
                                                 .arg(outDir.isEmpty() ? QString::fromUtf8("(未知)") : outDir)
                                                 .arg(probeText));
                } else if (code == 2) {
                    QMessageBox::information(
                        this, QString::fromUtf8("验收未过"),
                        QString::fromUtf8("求解结束但文献/验收门控未通过（exit=2）。\n"
                                          "已打开后处理；详见 validation_report.json / metrics/。\n%1")
                            .arg(outDir));
                }
            }
        }
    } else {
        statusBar()->showMessage(QString::fromUtf8("失败"));
        appendLog(QString::fromUtf8("状态：失败。查看「计算」页日志。"));
        if (!lastNumericalAbort_.isEmpty()) {
            appendLog(lastNumericalAbort_);
            QMessageBox::warning(this, QString::fromUtf8("计算被数值门控中止"), lastNumericalAbort_);
            if (monitorTabs_)
                monitorTabs_->setCurrentIndex(0); // 时间步
        }
        if (workflowTabs_)
            workflowTabs_->setCurrentIndex(1);
        refreshResultsList();
        refreshMonitorCsv();
    }
    lastNumericalAbort_.clear();
    lastStage_.clear();
}

void MainWindow::loadParticleVtpsFromOutputs() {
    if (!project_ || !vtkView_)
        return;

    QStringList searchDirs = resultSearchDirs();

    // Prefer real particle dumps over domain bounding boxes.
    auto isDomainOnly = [](const QString &name) {
        return name.contains("ShapeSPH", Qt::CaseInsensitive) ||
               name.contains("SystemDomain", Qt::CaseInsensitive);
    };

    // Keep the newest file per body prefix (text before _ite_ / before last _).
    QMap<QString, QPair<QDateTime, QString>> best;
    for (const auto &dirPath : searchDirs) {
        QDir dir(dirPath);
        if (!dir.exists())
            continue;
        const auto files = dir.entryInfoList({"*.vtp"}, QDir::Files, QDir::Time);
        for (const auto &fi : files) {
            if (isDomainOnly(fi.fileName()))
                continue;
            QString key = fi.completeBaseName();
            const int ite = key.indexOf("_ite_");
            if (ite > 0)
                key = key.left(ite);
            const auto prev = best.value(key);
            if (!best.contains(key) || fi.lastModified() > prev.first)
                best.insert(key, {fi.lastModified(), fi.absoluteFilePath()});
        }
    }

    if (best.isEmpty()) {
        appendLog(QString::fromUtf8("未找到粒子 VTP（已搜 output / output_backup / frames）。可手动「加载 VTP…」。"));
        appendLog(QString::fromUtf8("提示：若只有 ShapeSPHSystemDomain.vtp，那是包围盒不是粒子。"));
        return;
    }

    int loaded = 0;
    for (auto it = best.begin(); it != best.end(); ++it) {
        const QString path = it.value().second;
        const QString label = QString::fromUtf8("粒子:") + QFileInfo(path).fileName();
        if (vtkView_->addVtp(path, label, false)) {
            ++loaded;
            appendLog(QString::fromUtf8("已载入粒子 VTP: ") + path);
        }
    }
    if (loaded > 0) {
        if (project_->isValidation)
            vtkView_->fitParticleRadiusToCloud();
        else if (paramPanel_)
            vtkView_->setParticleRadius(qMax(paramPanel_->particleSpacing() * 0.5, 0.002));
        vtkView_->showParticlesOnly();
        statusBar()->showMessage(
            QString::fromUtf8("已叠加 %1 组粒子（玻璃域几何已隐藏，可在左侧重新勾选）").arg(loaded));
    }
}

void MainWindow::harvestValidationPostFrames() {
    if (!project_ || !project_->isValidation)
        return;
    const QString binDir = workingDirForExe(resolveRunExe());
    if (binDir.isEmpty())
        return;
    const QString outDir = binDir + QStringLiteral("/output");
    QDir().mkpath(outDir);

    QString linuxSrc = qEnvironmentVariable("OPHELIE_LINUX_SRC");
    const QString appDir = QCoreApplication::applicationDirPath();
    const QStringList srcCands = {
        linuxSrc,
        QDir(appDir).absoluteFilePath(QStringLiteral("../share")),
        QDir(repoRoot_).absoluteFilePath(QStringLiteral("docs/ophelie/software/linux_src")),
    };
    linuxSrc.clear();
    for (const QString &c : srcCands) {
        if (!c.isEmpty() && QFileInfo::exists(c + QStringLiteral("/coldcrucible_solver/validation.py"))) {
            linuxSrc = QDir(c).absolutePath();
            break;
        }
    }
    if (linuxSrc.isEmpty()) {
        appendLog(QString::fromUtf8("未找到 coldcrucible_solver，跳过验证结果收帧。"));
        return;
    }

    const QString script = QDir(outDir).filePath(QStringLiteral("_ophelie_harvest_frames.py"));
    QFile sf(script);
    if (!sf.open(QIODevice::WriteOnly | QIODevice::Truncate | QIODevice::Text))
        return;
    sf.write(
        "import sys\n"
        "from pathlib import Path\n"
        "sys.path.insert(0, sys.argv[1])\n"
        "from coldcrucible_solver.validation import _harvest_vtp_frames\n"
        "run = Path(sys.argv[2])\n"
        "roots = [Path(p) for p in sys.argv[3:] if Path(p).exists()]\n"
        "rels = _harvest_vtp_frames(roots, run)\n"
        "print(len(rels))\n");
    sf.close();

    QProcess proc;
    proc.setProcessChannelMode(QProcess::MergedChannels);
    QProcessEnvironment env = QProcessEnvironment::systemEnvironment();
    env.insert(QStringLiteral("PYTHONPATH"), linuxSrc);
    proc.setProcessEnvironment(env);
    const QStringList pyArgs = {
        script,
        QDir::toNativeSeparators(linuxSrc),
        QDir::toNativeSeparators(outDir),
        QDir::toNativeSeparators(binDir),
        QDir::toNativeSeparators(outDir),
        QDir::toNativeSeparators(binDir + QStringLiteral("/output_backup")),
    };
    proc.start(QStringLiteral("python"), pyArgs);
    if (!proc.waitForStarted(8000) || !proc.waitForFinished(120000)) {
        appendLog(QString::fromUtf8("验证结果收帧未完成（python）。"));
        proc.kill();
        return;
    }
    const QString out = QString::fromLocal8Bit(proc.readAllStandardOutput()).trimmed();
    appendLog(QString::fromUtf8("验证结果已收入 output/frames （Linux 同一套收帧）: ") + out);
}

void MainWindow::saveCaseJson() {
    if (!project_) {
        QMessageBox::warning(this, QString::fromUtf8("保存"), QString::fromUtf8("未加载项目"));
        return;
    }
    syncParamsToProject();
    QFile f(project_->path);
    if (!f.open(QIODevice::WriteOnly | QIODevice::Truncate)) {
        QMessageBox::warning(this, QString::fromUtf8("保存失败"), project_->path);
        return;
    }
    f.write(QJsonDocument(project_->raw).toJson(QJsonDocument::Indented));
    f.close();
    info_->setPlainText(QString::fromUtf8(QJsonDocument(project_->raw).toJson(QJsonDocument::Indented)));
    appendLog(QString::fromUtf8("已保存参数到 ") + project_->path);
    statusBar()->showMessage(QString::fromUtf8("参数已保存"));
}

void MainWindow::runRelax() {
    if (!project_ || solver_->isRunning())
        return;
    if (project_->isValidation) {
        if (project_->skipPrepare || project_->prepareBinaryKey.isEmpty()) {
            QMessageBox::information(this, QString::fromUtf8("专项算例"),
                                     QString::fromUtf8("本案无需生成粒子，请直接「开始计算」。"));
            return;
        }
        if (!QFileInfo::exists(project_->relaxExe)) {
            QMessageBox::warning(
                this, QString::fromUtf8("无法生成粒子"),
                QString::fromUtf8("专项算例 prepare 二进制缺失（Windows 上部分仍在编译/适配中）：\n") +
                    project_->relaxExe);
            return;
        }
        setBusy(true);
        lastStage_ = "relax";
        clearStepHistory();
        updateMonitorIdle();
        solveWallTimer_.restart();
        appendLog("==== validation prepare / relax ====");
        appendLog("EXE: " + project_->relaxExe);
        solver_->start(project_->relaxExe, project_->relaxArgs, workingDirForExe(project_->relaxExe),
                       solverEnvForCurrent());
        return;
    }
    if (!QFileInfo::exists(project_->relaxExe)) {
        QMessageBox::warning(this, QString::fromUtf8("无法运行"),
                             QString::fromUtf8("找不到 relax exe:\n") + project_->relaxExe);
        return;
    }
    const QString bodies = selectedBodiesCsv();
    if (project_->stirringEnabled && bodies.isEmpty()) {
        QMessageBox::warning(this, QString::fromUtf8("无法生成粒子"),
                             QString::fromUtf8("请在「生成粒子」中至少勾选：\n"
                                               "· 熔体\n· 桨\n· 壁面\n\n"
                                               "坩埚壳体 STL 仅用于显示，不参与生成粒子。"));
        return;
    }
    if (project_->stirringEnabled && bodies != QLatin1String("all")) {
        const bool hasWall = bodies.contains(QLatin1String("wall"));
        const bool hasGlass = bodies.contains(QLatin1String("glass"));
        QString extra;
        if (hasWall && !hasGlass)
            extra = QString::fromUtf8(
                "\n\n注意：勾选「壁面」时 LevelSet 覆盖整个熔体液腔外壳，"
                "Windows CPU 上可能要数分钟，日志长时间停在 device=… 也属正常，不是死机。"
                "若已有完整 Reload，通常只需勾选「桨」即可。");
        const auto ans = QMessageBox::question(
            this, QString::fromUtf8("部分生成粒子"),
            QString::fromUtf8(
                "当前只生成：%1\n\n"
                "只会重建勾选的体；其余体会从已有 Reload.xml 合并保留。\n"
                "若还没有完整 Reload（熔体+桨+壁面），请改勾「全部」或先跑一次 all。%2\n\n"
                "继续？")
                .arg(bodies, extra),
            QMessageBox::Yes | QMessageBox::No, QMessageBox::Yes);
        if (ans != QMessageBox::Yes)
            return;
    }
    if (paramPanel_) {
        const QStringList geoProblems = paramPanel_->validateGeometry();
        if (!geoProblems.isEmpty()) {
            QMessageBox::warning(this, QString::fromUtf8("无法生成粒子"), geoProblems.join('\n'));
            return;
        }
    }
    syncParamsToProject();
    const QStringList args = relaxArgsForCurrent();
    setBusy(true);
    lastStage_ = "relax";
    clearStepHistory();
    if (monitorPlot_)
        monitorPlot_->clearLiveSeries();
    stepHistoryIntervalHint_ = 0.0;
    updateMonitorIdle();
    solveWallTimer_.restart();
    if (monitorWall_)
        monitorWall_->setText(QString::fromUtf8("已用时 0.0 s"));
    if (residLog_)
        residLog_->clear();
    appendLog("==== relax（生成粒子）====");
    appendLog(QString::fromUtf8("选中求解体: ") +
              (project_->stirringEnabled ? bodies : QString::fromUtf8("NC GlassBody（熔体）")));
    appendLog("ARGS: " + args.join(' '));
    {
        QJsonObject e;
        e.insert("event", "started");
        e.insert("stage", "relax");
        e.insert("exe", project_->relaxExe);
        e.insert("args", args.join(' '));
        if (paramPanel_ && project_->stirringEnabled)
            e.insert("paddle_z_min_m", paramPanel_->paddleZMinMeters());
        appendRunEvent(e);
    }
    solver_->start(project_->relaxExe, args, workingDirForExe(project_->relaxExe), solverEnvForCurrent());
}

bool MainWindow::stageTeam7Inputs(QString *error) const {
    const QString binDir = workingDirForExe(resolveRunExe());
    const QString refDst = QDir(binDir).filePath(QStringLiteral("reference_data/team7"));
    QDir().mkpath(refDst);
    const QStringList refRoots = {
        QDir(binDir).absoluteFilePath(QStringLiteral("../../reference_data/team7")),
        QDir(repoRoot_).filePath(
            QStringLiteral("tests/extra_source_and_tests/team7_aphi_ck/3d_examples/reference_data/team7")),
        QDir(defaultBuildRoot_)
            .filePath(QStringLiteral("tests/extra_source_and_tests/team7_aphi_ck/3d_examples/"
                                     "test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin/reference_data/team7")),
    };
    const QStringList refNames = {QStringLiteral("TEAM7_Bz_A1_B1_reference_mT.csv"),
                                  QStringLiteral("TEAM7_Bz_A2_B2_reference_mT.csv")};
    for (const QString &name : refNames) {
        const QString dst = QDir(refDst).filePath(name);
        if (QFileInfo::exists(dst))
            continue;
        bool copied = false;
        for (const QString &root : refRoots) {
            const QString src = QDir(root).filePath(name);
            if (QFileInfo::exists(src) && QFile::copy(src, dst)) {
                copied = true;
                break;
            }
        }
        if (!copied) {
            if (error)
                *error = QString::fromUtf8("找不到 TEAM7 文献曲线：") + name;
            return false;
        }
    }

    // Fresh particle_generation_em writes unified Reload.xml; older kits use Coil/Plate/Air_rld.xml.
    auto hasKit = [](const QString &dir) {
        const bool meta = QFileInfo::exists(QDir(dir).filePath(QStringLiteral("team7_native_geometry.txt")));
        if (!meta)
            return false;
        if (QFileInfo::exists(QDir(dir).filePath(QStringLiteral("Reload.xml"))))
            return true;
        return QFileInfo::exists(QDir(dir).filePath(QStringLiteral("Coil_rld.xml"))) &&
               QFileInfo::exists(QDir(dir).filePath(QStringLiteral("Plate_rld.xml"))) &&
               QFileInfo::exists(QDir(dir).filePath(QStringLiteral("Air_rld.xml")));
    };
    const QString alias = QStringLiteral("multires_legacy_dp3_l2");
    const QString preset = QStringLiteral("multires_legacy_dp3_l2_fb08");
    const QString casesRoot = QDir(binDir).filePath(QStringLiteral("reload_cases"));
    const QString aliasDir = QDir(casesRoot).filePath(alias);
    if (hasKit(aliasDir))
        return true;

    const QString rel = QStringLiteral("tests/extra_source_and_tests/team7_aphi_ck/frozen_assets/reload_cases/") + preset;
    const QString genCase = QStringLiteral(
        "tests/extra_source_and_tests/team7_aphi_ck/3d_examples/particle_generation_em/bin/reload_cases/") +
                            alias;
    QStringList kits;
    const QString envKit = qEnvironmentVariable("OPHELIE_TEAM7_RELOAD");
    if (!envKit.isEmpty())
        kits << envKit;
    kits << QDir(defaultBuildRoot_).filePath(genCase)
         << QDir(QCoreApplication::applicationDirPath()).absoluteFilePath(QStringLiteral("../runtime/") + genCase)
         << QDir(repoRoot_).filePath(rel) << QDir(defaultBuildRoot_).filePath(rel)
         << QDir(QCoreApplication::applicationDirPath()).absoluteFilePath(QStringLiteral("../runtime/") + rel)
         << QDir(casesRoot).filePath(preset) << QDir(binDir).filePath(QStringLiteral("reload"));
    QString found;
    for (const QString &kit : kits) {
        if (hasKit(kit)) {
            found = QDir(kit).absolutePath();
            break;
        }
    }
    if (found.isEmpty()) {
        if (error) {
            *error = QString::fromUtf8(
                         "TEAM7 需要粒子包：Reload.xml（或 Coil/Plate/Air_rld.xml）加上 team7_native_geometry.txt。\n"
                         "请放到：\n%1\n"
                         "也可把 OPHELIE_TEAM7_RELOAD 指到该目录。本机可用 particle_generation_em 从 STL 生成。\n"
                         "文献 Bz 曲线已经备好。")
                         .arg(QDir::toNativeSeparators(aliasDir));
        }
        return false;
    }

    QDir().mkpath(casesRoot);
    if (QFileInfo(aliasDir).exists())
        QDir(aliasDir).removeRecursively();
    QProcess link;
    link.start(QStringLiteral("cmd.exe"),
               {QStringLiteral("/d"), QStringLiteral("/c"), QStringLiteral("mklink"), QStringLiteral("/J"),
                QDir::toNativeSeparators(aliasDir), QDir::toNativeSeparators(found)});
    if (!link.waitForFinished(15000) || !hasKit(aliasDir)) {
        QDir().mkpath(aliasDir);
        const QStringList files = {QStringLiteral("Reload.xml"), QStringLiteral("Coil_rld.xml"),
                                   QStringLiteral("Plate_rld.xml"), QStringLiteral("Air_rld.xml"),
                                   QStringLiteral("team7_native_geometry.txt")};
        for (const QString &f : files) {
            const QString src = QDir(found).filePath(f);
            const QString dst = QDir(aliasDir).filePath(f);
            if (QFileInfo::exists(src))
                QFile::copy(src, dst);
        }
    }
    if (!hasKit(aliasDir)) {
        if (error)
            *error = QString::fromUtf8("粒子目录已找到，但没能放到求解器的 reload_cases 下：\n") + found;
        return false;
    }

    // Probe bodies still construct LevelSet from STL even when particles come from Reload.xml.
    const QString inputDir = QDir(binDir).filePath(QStringLiteral("input"));
    QDir().mkpath(inputDir);
    const QStringList stlNames = {QStringLiteral("coil.stl"), QStringLiteral("plate.stl")};
    const QStringList stlRoots = {
        QDir(defaultBuildRoot_)
            .filePath(QStringLiteral(
                "tests/extra_source_and_tests/team7_aphi_ck/3d_examples/particle_generation_em/bin/input")),
        QDir(repoRoot_).filePath(
            QStringLiteral("tests/extra_source_and_tests/team7_aphi_ck/3d_examples/particle_generation_em/data")),
        QDir(QCoreApplication::applicationDirPath())
            .absoluteFilePath(QStringLiteral(
                "../runtime/tests/extra_source_and_tests/team7_aphi_ck/3d_examples/particle_generation_em/bin/input")),
    };
    for (const QString &name : stlNames) {
        const QString dst = QDir(inputDir).filePath(name);
        if (QFileInfo::exists(dst))
            continue;
        bool copied = false;
        for (const QString &root : stlRoots) {
            const QString src = QDir(root).filePath(name);
            if (QFileInfo::exists(src) && QFile::copy(src, dst)) {
                copied = true;
                break;
            }
        }
        if (!copied) {
            if (error)
                *error = QString::fromUtf8("找不到 TEAM7 几何 STL：") + name +
                         QString::fromUtf8("\n请放到：\n") + QDir::toNativeSeparators(inputDir);
            return false;
        }
    }
    return true;
}

bool MainWindow::ensureFzgReloadReady(QString *error) const {
    if (!project_ || project_->binaryKey != QLatin1String("val_fzg"))
        return true;
    QString reloadDir;
    for (const QString &a : project_->runArgs) {
        if (a.startsWith(QLatin1String("--reload-dir="))) {
            reloadDir = a.mid(QStringLiteral("--reload-dir=").size());
            break;
        }
    }
    if (reloadDir.isEmpty()) {
        const QString relaxBin = QFileInfo(project_->relaxExe).absolutePath();
        reloadDir = QDir(relaxBin).filePath(QStringLiteral("reload"));
    }
    const QString reloadXml = QDir(reloadDir).filePath(QStringLiteral("Reload.xml"));
    if (QFileInfo::exists(reloadXml))
        return true;
    if (error) {
        *error = QString::fromUtf8(
                     "FZG 还没有粒子 Reload（缺少 Reload.xml）。\n"
                     "请先点「生成粒子」，完成后再「开始计算」。\n\n"
                     "期望路径：\n%1")
                     .arg(QDir::toNativeSeparators(reloadXml));
    }
    return false;
}

void MainWindow::runSolve() {
    if (!project_ || solver_->isRunning())
        return;
    const QString runExe = resolveRunExe();
    if (!QFileInfo::exists(runExe)) {
        QMessageBox::warning(
            this, QString::fromUtf8("无法运行"),
            QString::fromUtf8("找不到求解程序:\n") + runExe +
                (project_->isValidation
                     ? QString::fromUtf8("\n\n提示：请确认 runtime 中已包含该专项算例二进制。")
                     : QString()));
        return;
    }
    if (!project_->isValidation && paramPanel_ && paramPanel_->heatingEnabled() &&
        paramPanel_->absorbedPowerWatts() <= 0.0) {
        QMessageBox::warning(this, QString::fromUtf8("无法运行"),
                             QString::fromUtf8("请设置大于 0 的吸收功率，或改回「无热源（等温）」。"));
        return;
    }
    if (!project_->isValidation && paramPanel_) {
        const QStringList geoProblems = paramPanel_->validateGeometry();
        if (!geoProblems.isEmpty()) {
            QMessageBox::warning(this, QString::fromUtf8("无法运行"), geoProblems.join('\n'));
            return;
        }
    }
    if (!project_->isValidation)
        syncParamsToProject();
    QStringList args = runArgsForCurrent();
    if (project_->isValidation && project_->binaryKey == QLatin1String("val_team7")) {
        bool hasVtp = false;
        for (const QString &a : args) {
            if (a.startsWith(QLatin1String("--team7-write-vtp")))
                hasVtp = true;
        }
        if (!hasVtp)
            args << QStringLiteral("--team7-write-vtp");
    }
    if (!project_->isValidation && !project_->stirringEnabled) {
        for (const QString &a : args) {
            if (!a.startsWith(QLatin1String("--init-T-rz-csv=")))
                continue;
            const QString p = a.mid(QStringLiteral("--init-T-rz-csv=").size());
            if (!QFileInfo::exists(p)) {
                QMessageBox::warning(
                    this, QString::fromUtf8("无法运行"),
                    QString::fromUtf8("找不到 GPT 初温表：\n%1\n"
                                      "自然对流出厂工况需要该 CSV，且必须配合平顶滑移边界。")
                        .arg(p));
                return;
            }
        }
    }

    // Stage Restart_*.xml for mid-run resume (Linux run.py contract).
    if (!project_->isValidation && paramPanel_ && paramPanel_->restartStep() > 0) {
        const QString cwd = workingDirForExe(runExe);
        const QString destRestart = QDir(cwd).filePath(QStringLiteral("restart"));
        QString err;
        if (!stageRestartFilesForStep(paramPanel_->restartStep(), destRestart, &err)) {
            QMessageBox::warning(this, QString::fromUtf8("断点续算失败"), err);
            return;
        }
        bool hasRestartDir = false;
        for (QString &a : args) {
            if (a.startsWith(QLatin1String("--restart-dir="))) {
                a = QStringLiteral("--restart-dir=") + destRestart;
                hasRestartDir = true;
            }
        }
        if (!hasRestartDir)
            args << (QStringLiteral("--restart-dir=") + destRestart);
        appendLog(QString::fromUtf8("断点续算：已将 Restart_%1.xml 拷入 %2")
                      .arg(paramPanel_->restartStep(), 10, 10, QLatin1Char('0'))
                      .arg(destRestart));
    }

    if (project_->isValidation && project_->binaryKey == QLatin1String("val_team7")) {
        QString err;
        if (!stageTeam7Inputs(&err)) {
            QMessageBox::warning(this, QString::fromUtf8("TEAM7 无法开始"), err);
            appendLog(err);
            return;
        }
        appendLog(QString::fromUtf8("TEAM7 文献曲线与冻结粒子已放到求解器目录。"));
    }
    if (project_->isValidation && project_->binaryKey == QLatin1String("val_fzg")) {
        QString err;
        if (!ensureFzgReloadReady(&err)) {
            QMessageBox::warning(this, QString::fromUtf8("FZG 无法开始"), err);
            appendLog(err);
            return;
        }
    }

    setBusy(true);
    lastStage_ = "run";
    lastNumericalAbort_.clear();
    clearStepHistory();
    if (monitorPlot_)
        monitorPlot_->clearLiveSeries();
    stepHistoryIntervalHint_ = 0.0;
    // Prefer UI「输出间隔」so the time-step table covers ~end/interval rows.
    for (const auto &a : args) {
        if (a.startsWith(QLatin1String("--state-record-interval="))) {
            stepHistoryIntervalHint_ = a.mid(QStringLiteral("--state-record-interval=").size()).toDouble();
            break;
        }
    }
    updateMonitorIdle();
    solveWallTimer_.restart();
    if (monitorWall_)
        monitorWall_->setText(QString::fromUtf8("已用时 0.0 s"));
    if (residLog_)
        residLog_->clear();
    if (monitorTabs_)
        monitorTabs_->setCurrentIndex(0); // 时间步；也可随时切到「监控」看实时曲线
    appendLog(project_->isValidation ? "==== validation run ====" : "==== run（求解）====");
    appendLog(QString::fromUtf8("监控曲线将按日志实时追加（断算也会保留已采到的点）"));
    if (stepHistoryIntervalHint_ > 0.0)
        appendLog(QString::fromUtf8("时间步表将累计进度行（输出间隔约 %1 s）")
                      .arg(stepHistoryIntervalHint_, 0, 'g', 4));
    appendLog(QString::fromUtf8("EXE: ") + runExe);
    if (project_->isValidation)
        appendLog(QString::fromUtf8("专项 binary_key=") + project_->binaryKey);
    else if (paramPanel_ && paramPanel_->heatingEnabled())
        appendLog(QString::fromUtf8("加热：给定吸收功率 %1 W").arg(paramPanel_->absorbedPowerWatts(), 0, 'g', 6));
    else
        appendLog(QString::fromUtf8("加热：无热源（等温）"));
    appendLog("ARGS: " + args.join(' '));
    {
        QJsonObject e;
        e.insert("event", "started");
        e.insert("stage", "run");
        e.insert("exe", runExe);
        e.insert("args", args.join(' '));
        e.insert("heating", !project_->isValidation && paramPanel_ && paramPanel_->heatingEnabled());
        e.insert("validation", project_->isValidation);
        appendRunEvent(e);
    }
    solver_->start(runExe, args, workingDirForExe(runExe), solverEnvForCurrent());
}

void MainWindow::stopSolver() {
    if (!solver_ || !solver_->isRunning())
        return;
    appendLog(QString::fromUtf8("正在停止求解（结束进程树）…"));
    statusBar()->showMessage(QString::fromUtf8("正在停止…"));
    solver_->stop();
    // Busy flag cleared in onSolverFinished once the process tree exits.
}

void MainWindow::openOutputDir() {
    if (!project_)
        return;
    const QString path = runOutputDir();
    QDir().mkpath(path);
    QDesktopServices::openUrl(QUrl::fromLocalFile(path));
}

QString MainWindow::cadImportToolPath() const {
    const QByteArray env = qgetenv("OPHELIE_CAD_IMPORT");
    if (!env.isEmpty() && QFileInfo::exists(QString::fromLocal8Bit(env)))
        return QString::fromLocal8Bit(env);

    const QString appDir = QCoreApplication::applicationDirPath();
    const QStringList nearApp = {
        appDir + QStringLiteral("/ophelie-cad-import.exe"),
        appDir + QStringLiteral("/ophelie-cad-import"),
        appDir + QStringLiteral("/../bin/ophelie-cad-import.exe"),
        QDir(repoRoot_).absoluteFilePath("docs/ophelie/software/windows/bin/ophelie-cad-import.exe"),
        QDir(repoRoot_).absoluteFilePath("docs/ophelie/software/linux_src/bin/ophelie-cad-import.exe"),
        QDir(repoRoot_).absoluteFilePath("docs/ophelie/software/linux_src/cad_import/build/Release/ophelie-cad-import.exe"),
        QStringLiteral("D:/sxbuild-cad-import/Release/ophelie-cad-import.exe"),
    };
    for (const QString &p : nearApp) {
        if (QFileInfo::exists(p))
            return QFileInfo(p).absoluteFilePath();
    }
    const QString which = QStandardPaths::findExecutable(QStringLiteral("ophelie-cad-import"));
    if (!which.isEmpty())
        return which;
    return {};
}

bool MainWindow::convertCadToStl(const QString &cadPath, const QString &stlOutPath,
                                 const QString &reportPath, QString *error) const {
    const QString tool = cadImportToolPath();
    if (tool.isEmpty()) {
        if (error)
            *error = QString::fromUtf8(
                "找不到 CAD 导入工具 ophelie-cad-import。请先编译 docs/ophelie/software/linux_src/cad_import，"
                "或设置环境变量 OPHELIE_CAD_IMPORT。");
        return false;
    }
    double lin_m = 1.0e-4;
    QStringList args;
    args << QStringLiteral("--input") << cadPath << QStringLiteral("--output") << stlOutPath
         << QStringLiteral("--report") << reportPath << QStringLiteral("--output-unit")
         << QStringLiteral("mm") << QStringLiteral("--linear-deflection-m") << QString::number(lin_m, 'g', 8)
         << QStringLiteral("--angular-deflection-rad") << QStringLiteral("0.2")
         << QStringLiteral("--mode") << QStringLiteral("volume");

    QProcess proc;
    proc.setProcessChannelMode(QProcess::MergedChannels);
    // Ensure OCCT DLLs from vcpkg are visible when launching from the desktop.
    QProcessEnvironment pe = QProcessEnvironment::systemEnvironment();
    const QString vcpkgBin = QStringLiteral("D:/VCPKG/vcpkg/installed/x64-windows/bin");
    pe.insert("PATH", vcpkgBin + ";" + pe.value("PATH"));
    proc.setProcessEnvironment(pe);
    proc.start(tool, args);
    if (!proc.waitForStarted(10000)) {
        if (error)
            *error = QString::fromUtf8("无法启动 CAD 转换工具: %1").arg(tool);
        return false;
    }
    const qint64 deadline = QDateTime::currentMSecsSinceEpoch() + 10LL * 60LL * 1000LL;
    while (!proc.waitForFinished(200)) {
        QCoreApplication::processEvents(QEventLoop::AllEvents, 50);
        if (proc.state() == QProcess::NotRunning)
            break;
        if (QDateTime::currentMSecsSinceEpoch() > deadline) {
            proc.kill();
            proc.waitForFinished(3000);
            if (error)
                *error = QString::fromUtf8("CAD 转换超时（>10 分钟）");
            return false;
        }
    }
    const QByteArray out = proc.readAllStandardOutput() + proc.readAllStandardError();
    if (proc.exitStatus() != QProcess::NormalExit || proc.exitCode() != 0) {
        QString detail = QString::fromLocal8Bit(out).trimmed();
        if (error)
            *error = QString::fromUtf8("CAD 转换失败 (exit=%1)\n%2").arg(proc.exitCode()).arg(detail);
        return false;
    }
    if (!QFileInfo::exists(stlOutPath)) {
        if (error)
            *error = QString::fromUtf8("CAD 转换未写出 STL: %1").arg(stlOutPath);
        return false;
    }
    return true;
}

void MainWindow::loadStlInView() {
    const QString start = project_ ? project_->dataDir : repoRoot_;
    const auto paths = QFileDialog::getOpenFileNames(
        this, QString::fromUtf8("导入几何（可多选）"), start,
        QString::fromUtf8(
            "几何 (*.stl *.STL *.step *.STEP *.stp *.STP *.iges *.IGES *.igs *.IGS);;"
            "STL (*.stl *.STL);;STEP (*.step *.STEP *.stp *.STP);;"
            "IGES (*.iges *.IGES *.igs *.IGS)"));
    if (paths.isEmpty())
        return;
    int ok = 0;
    for (int i = 0; i < paths.size(); ++i) {
        const bool last = (i + 1 == paths.size());
        QString path = paths[i];
        const QString ext = QFileInfo(path).suffix().toLower();
        const bool isCad = (ext == QLatin1String("step") || ext == QLatin1String("stp") ||
                            ext == QLatin1String("iges") || ext == QLatin1String("igs"));
        if (isCad) {
            statusBar()->showMessage(QString::fromUtf8("正在转换 CAD → STL…"), 0);
            const QString job = QDir::temp().absoluteFilePath(
                QStringLiteral("ophelie_cad_%1").arg(QDateTime::currentMSecsSinceEpoch()));
            QDir().mkpath(job);
            const QString stlTmp = job + QStringLiteral("/converted.stl");
            const QString reportTmp = job + QStringLiteral("/import.json");
            QString err;
            appendLog(QString::fromUtf8("CAD 转换中: ") + path);
            if (!convertCadToStl(path, stlTmp, reportTmp, &err)) {
                appendLog(QString::fromUtf8("CAD 转换失败: ") + err);
                QMessageBox::warning(this, QString::fromUtf8("CAD 导入"), err);
                continue;
            }
            appendLog(QString::fromUtf8("CAD 已转为 STL: ") + stlTmp +
                      (QFileInfo::exists(reportTmp) ? (QStringLiteral("（报告 ") + reportTmp + ")") : QString()));
            path = stlTmp;
            statusBar()->clearMessage();
        }
        if (vtkView_->addStl(path, QString(), last)) {
            ++ok;
            appendLog(QString::fromUtf8("已加载到视窗: ") + path);
        } else {
            appendLog(QString::fromUtf8("STL 加载失败: ") + path);
        }
    }
    if (ok == 0)
        QMessageBox::warning(this, "VTK", QString::fromUtf8("所选几何均未能加载到视窗"));
}

void MainWindow::loadVtpInView() {
    const auto paths = QFileDialog::getOpenFileNames(
        this, QString::fromUtf8("加载 VTP（可多选）"), defaultBuildRoot_, "VTP (*.vtp)");
    if (paths.isEmpty())
        return;
    int ok = 0;
    for (int i = 0; i < paths.size(); ++i) {
        const bool last = (i + 1 == paths.size());
        if (vtkView_->addVtp(paths[i], QString(), last)) {
            ++ok;
            appendLog(QString::fromUtf8("手动加载 VTP: ") + paths[i]);
        } else {
            appendLog(QString::fromUtf8("VTP 加载失败: ") + paths[i]);
        }
    }
    if (ok == 0)
        QMessageBox::warning(this, "VTK", QString::fromUtf8("所选 VTP 均加载失败"));
}

QString MainWindow::resolveParaViewExe(bool promptIfMissing) {
    QSettings settings(QStringLiteral("OPHELIE"), QStringLiteral("Desktop"));
    QStringList candidates;

    const QString saved = settings.value(QStringLiteral("paraview_exe")).toString();
    if (!saved.isEmpty())
        candidates << saved;
    const QString envExe = qEnvironmentVariable("PARAVIEW_EXE");
    if (!envExe.isEmpty())
        candidates << envExe;

    // Auto-scan common Windows install roots (ParaView 5.x / 6.x, …).
    const QStringList roots = {
        QStringLiteral("C:/Program Files"),
        QStringLiteral("C:/Program Files (x86)"),
        QDir::homePath() + QStringLiteral("/AppData/Local"),
        QDir::homePath() + QStringLiteral("/AppData/Local/Programs"),
    };
    QStringList discovered;
    for (const QString &root : roots) {
        QDir dir(root);
        if (!dir.exists())
            continue;
        const QStringList dirs =
            dir.entryList(QStringList{QStringLiteral("ParaView*")}, QDir::Dirs | QDir::NoDotAndDotDot, QDir::Name);
        for (const QString &d : dirs) {
            const QString exe = dir.absoluteFilePath(d + QStringLiteral("/bin/paraview.exe"));
            if (QFileInfo::exists(exe))
                discovered << exe;
        }
    }
    // Prefer newest folder name last → reverse so 6.0 before 5.x when sorted ascending Name.
    std::reverse(discovered.begin(), discovered.end());
    candidates += discovered;
    candidates << QStringLiteral("paraview");

    for (const QString &exe : candidates) {
        if (exe.isEmpty())
            continue;
        if (exe != QLatin1String("paraview") && !QFileInfo::exists(exe))
            continue;
        // For bare "paraview", only accept if startDetached can find it — probe with where/which later.
        if (exe == QLatin1String("paraview"))
            continue;
        settings.setValue(QStringLiteral("paraview_exe"), QFileInfo(exe).absoluteFilePath());
        return QFileInfo(exe).absoluteFilePath();
    }

    if (!promptIfMissing)
        return {};

    const auto picked = QFileDialog::getOpenFileName(
        this, QString::fromUtf8("指定 ParaView 可执行文件（paraview.exe）"),
        QStringLiteral("C:/Program Files"),
#ifdef Q_OS_WIN
        QStringLiteral("ParaView (paraview.exe);;Executable (*.exe);;All (*.*)")
#else
        QStringLiteral("ParaView (paraview);;All (*.*)")
#endif
    );
    if (picked.isEmpty())
        return {};
    settings.setValue(QStringLiteral("paraview_exe"), QFileInfo(picked).absoluteFilePath());
    appendLog(QString::fromUtf8("已记住 ParaView 路径: ") + picked);
    return QFileInfo(picked).absoluteFilePath();
}

void MainWindow::openInParaView() {
    // Prefer current post-process frame / list selection; fall back to file picker.
    QString path;
    if (resultsTree_ && resultsTree_->currentItem())
        path = resultsTree_->currentItem()->data(0, Qt::UserRole).toString();
    if (path.isEmpty() && resultsSeriesCombo_ && resultsFrameSlider_) {
        const int s = resultsSeriesCombo_->currentIndex();
        const int f = resultsFrameSlider_->value();
        if (s >= 0 && s < resultSeriesFrames_.size()) {
            const auto &frames = resultSeriesFrames_[s];
            if (f >= 0 && f < frames.size())
                path = frames[f];
        }
    }
    if (path.isEmpty() || !QFileInfo::exists(path)) {
        QString startDir = project_ ? runOutputDir() : defaultBuildRoot_;
        path = QFileDialog::getOpenFileName(this, QString::fromUtf8("选择要在 ParaView 打开的文件"), startDir,
                                            QStringLiteral("VTK (*.vtp *.vtk *.pvd);;All (*.*)"));
    }
    if (path.isEmpty())
        return;

    QString exe = resolveParaViewExe(true);
    if (exe.isEmpty()) {
        QMessageBox::information(
            this, QString::fromUtf8("ParaView"),
            QString::fromUtf8(
                "未找到 ParaView。\n"
                "可安装后重试，或设置环境变量 PARAVIEW_EXE 指向 paraview.exe。\n"
                "将打开结果所在目录，便于手动查看。\n\n") +
                path);
        QDesktopServices::openUrl(QUrl::fromLocalFile(QFileInfo(path).absolutePath()));
        return;
    }

    if (QProcess::startDetached(exe, {QDir::toNativeSeparators(path)})) {
        appendLog(QString::fromUtf8("已用 ParaView 打开: ") + path + QStringLiteral("  (") + exe +
                  QStringLiteral(")"));
        statusBar()->showMessage(QString::fromUtf8("已启动 ParaView"), 4000);
        return;
    }

    // Stale saved path — clear and allow re-pick once.
    QSettings settings(QStringLiteral("OPHELIE"), QStringLiteral("Desktop"));
    if (settings.value(QStringLiteral("paraview_exe")).toString() == exe)
        settings.remove(QStringLiteral("paraview_exe"));
    exe = resolveParaViewExe(true);
    if (!exe.isEmpty() && QProcess::startDetached(exe, {QDir::toNativeSeparators(path)})) {
        appendLog(QString::fromUtf8("已用 ParaView 打开: ") + path);
        return;
    }
    QMessageBox::warning(this, QString::fromUtf8("ParaView"),
                         QString::fromUtf8("无法启动 ParaView：\n") + exe);
}
