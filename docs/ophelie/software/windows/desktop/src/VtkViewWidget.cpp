#include "VtkViewWidget.h"

#include <QComboBox>
#include <QDoubleSpinBox>
#include <QIcon>
#include <QLabel>
#include <QListWidget>
#include <QListWidgetItem>
#include <QPainter>
#include <QPixmap>
#include <QPushButton>
#include <QHBoxLayout>
#include <QSet>
#include <QSizePolicy>
#include <QSlider>
#include <QVBoxLayout>
#include <QFileInfo>
#include <QSignalBlocker>
#include <QtGlobal>

#include <cmath>

#include <QVTKOpenGLNativeWidget.h>
#include <vtkActor.h>
#include <vtkAxesActor.h>
#include <vtkCamera.h>
#include <vtkCylinderSource.h>
#include <vtkDataArray.h>
#include <vtkFloatArray.h>
#include <vtkGenericOpenGLRenderWindow.h>
#include <vtkLookupTable.h>
#include <vtkOrientationMarkerWidget.h>
#include <vtkPlane.h>
#include <vtkPointData.h>
#include <vtkPointGaussianMapper.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkProperty.h>
#include <vtkRenderer.h>
#include <vtkScalarBarActor.h>
#include <vtkSTLReader.h>
#include <vtkTextProperty.h>
#include <vtkTransform.h>
#include <vtkTransformPolyDataFilter.h>
#include <vtkVertexGlyphFilter.h>
#include <vtkXMLPolyDataReader.h>
#include <vtkNew.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace {
const double kPalette[][3] = {
    {0.78, 0.82, 0.86}, {0.85, 0.55, 0.22}, {0.35, 0.70, 0.85}, {0.90, 0.75, 0.20},
    {0.55, 0.45, 0.75}, {0.25, 0.72, 0.70}, {0.70, 0.70, 0.55}, {0.90, 0.45, 0.45},
};
constexpr int kPaletteN = static_cast<int>(sizeof(kPalette) / sizeof(kPalette[0]));
constexpr double kRadiusMin = 0.0002;
constexpr double kRadiusMax = 0.020;
constexpr int kSliderMax = 1000;

int radiusToSlider(double r) {
    const double t = (std::log(r) - std::log(kRadiusMin)) / (std::log(kRadiusMax) - std::log(kRadiusMin));
    return qBound(0, static_cast<int>(std::lround(t * kSliderMax)), kSliderMax);
}
double sliderToRadius(int s) {
    const double t = static_cast<double>(s) / static_cast<double>(kSliderMax);
    return std::exp(std::log(kRadiusMin) + t * (std::log(kRadiusMax) - std::log(kRadiusMin)));
}
} // namespace

QString VtkViewWidget::roleDisplayName(const QString &role) {
    if (role == "crucible")
        return QString::fromUtf8("玻璃域");
    if (role == "coil")
        return QString::fromUtf8("感应线圈");
    if (role == "cooling_pipes")
        return QString::fromUtf8("冷却管");
    if (role == "thermocouple")
        return QString::fromUtf8("热电偶");
    if (role == "paddle")
        return QString::fromUtf8("搅拌桨（装配参考）");
    if (role == "paddle_solver")
        return QString::fromUtf8("搅拌桨（计算网格）");
    if (role.startsWith("粒子:") || role.contains("GlassBody") || role.contains("Fluid"))
        return QString::fromUtf8("流体粒子");
    if (role.contains("Wall") || role.contains("Rotor"))
        return role;
    return role.isEmpty() ? QString::fromUtf8("几何") : role;
}

QColor VtkViewWidget::roleColor(const QString &role) {
    if (role == "crucible")
        return QColor(170, 175, 185);
    if (role == "coil")
        return QColor(200, 120, 50);
    if (role == "cooling_pipes")
        return QColor(70, 150, 200);
    if (role == "thermocouple")
        return QColor(220, 190, 60);
    if (role == "paddle")
        return QColor(160, 140, 200); // lighter: CAD reference
    if (role == "paddle_solver")
        return QColor(70, 110, 200); // darker: solver mesh
    return QColor(40, 200, 190); // particles default
}

QString VtkViewWidget::fieldDisplayName(const QString &field) {
    if (field.isEmpty() || field == QLatin1String("solid"))
        return QString::fromUtf8("纯色（不上色）");
    if (field == QLatin1String("Temperature"))
        return QString::fromUtf8("温度 Temperature");
    if (field == QLatin1String("Pressure"))
        return QString::fromUtf8("压力 Pressure");
    if (field == QLatin1String("Velocity"))
        return QString::fromUtf8("速度 |V| Velocity");
    if (field == QLatin1String("JouleHeat"))
        return QString::fromUtf8("焦耳热 JouleHeat");
    if (field == QLatin1String("VonMisesStress"))
        return QString::fromUtf8("von Mises 应力");
    if (field == QLatin1String("Density"))
        return QString::fromUtf8("密度 Density");
    if (field == QLatin1String("Mass"))
        return QString::fromUtf8("质量 Mass");
    if (field == QLatin1String("VolumetricMeasure"))
        return QString::fromUtf8("体积测度 Vol");
    if (field == QLatin1String("BackgroundPressure"))
        return QString::fromUtf8("背景压力");
    if (field == QLatin1String("DensityChangeRate"))
        return QString::fromUtf8("密度变化率");
    return field;
}

VtkViewWidget::VtkViewWidget(QWidget *parent) : QWidget(parent) {
    auto *root = new QVBoxLayout(this);
    root->setContentsMargins(0, 0, 0, 0);
    root->setSpacing(2);

    hint_ = new QLabel(QString::fromUtf8("三维视窗 — 勾选控制显隐；剖切可切开查看内部粒子"), this);
    hint_->setStyleSheet("color:#cfd8dc; background:#1b2228; padding:4px 8px;");
    hint_->setWordWrap(true);
    root->addWidget(hint_);

    auto *row = new QHBoxLayout();
    auto *leftCol = new QVBoxLayout();
    leftCol->addWidget(new QLabel(QString::fromUtf8("显示"), this));
    btnDisplayGeom_ = new QPushButton(QString::fromUtf8("仅几何"), this);
    btnDisplayParticles_ = new QPushButton(QString::fromUtf8("仅粒子"), this);
    btnDisplayBoth_ = new QPushButton(QString::fromUtf8("几何+粒子"), this);
    for (auto *b : {btnDisplayGeom_, btnDisplayParticles_, btnDisplayBoth_}) {
        b->setCheckable(true);
        leftCol->addWidget(b);
    }
    btnDisplayBoth_->setChecked(true);
    btnDisplayGeom_->setToolTip(QString::fromUtf8("隐藏全部粒子，只留几何"));
    btnDisplayParticles_->setToolTip(QString::fromUtf8("隐藏全部几何（含玻璃域），只留粒子"));
    btnDisplayBoth_->setToolTip(QString::fromUtf8("几何和粒子一起显示；下面仍可单独勾选"));
    connect(btnDisplayGeom_, &QPushButton::clicked, this, [this]() { showGeometryOnly(); });
    connect(btnDisplayParticles_, &QPushButton::clicked, this, [this]() { showParticlesOnly(); });
    connect(btnDisplayBoth_, &QPushButton::clicked, this, [this]() { showGeometryAndParticles(); });

    leftCol->addWidget(new QLabel(QString::fromUtf8("装配 / 粒子"), this));
    layerList_ = new QListWidget(this);
    layerList_->setMinimumWidth(180);
    layerList_->setMaximumWidth(260);
    layerList_->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Expanding);
    connect(layerList_, &QListWidget::itemChanged, this, &VtkViewWidget::onLayerItemChanged);
    leftCol->addWidget(layerList_, 1);

    radiusLabel_ = new QLabel(this);
    leftCol->addWidget(radiusLabel_);
    radiusSpin_ = new QDoubleSpinBox(this);
    radiusSpin_->setDecimals(5);
    radiusSpin_->setRange(kRadiusMin, kRadiusMax);
    radiusSpin_->setSingleStep(0.0005);
    radiusSpin_->setValue(particleRadius_);
    radiusSpin_->setSuffix(" m");
    connect(radiusSpin_, qOverload<double>(&QDoubleSpinBox::valueChanged), this, &VtkViewWidget::onRadiusSpinChanged);
    leftCol->addWidget(radiusSpin_);
    radiusSlider_ = new QSlider(Qt::Horizontal, this);
    radiusSlider_->setRange(0, kSliderMax);
    radiusSlider_->setValue(radiusToSlider(particleRadius_));
    connect(radiusSlider_, &QSlider::valueChanged, this, &VtkViewWidget::onRadiusSliderChanged);
    leftCol->addWidget(radiusSlider_);
    clipBtn_ = new QPushButton(QString::fromUtf8("剖切：关"), this);
    clipBtn_->setCheckable(true);
    connect(clipBtn_, &QPushButton::toggled, this, [this](bool on) { setClipEnabled(on); });
    leftCol->addWidget(clipBtn_);

    colorByLabel_ = new QLabel(QString::fromUtf8("着色场（后处理）"), this);
    leftCol->addWidget(colorByLabel_);
    colorByCombo_ = new QComboBox(this);
    colorByCombo_->setMinimumContentsLength(14);
    colorByCombo_->addItem(fieldDisplayName(QString()), QString());
    connect(colorByCombo_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &VtkViewWidget::onColorByChanged);
    leftCol->addWidget(colorByCombo_);
    rescaleColorBtn_ = new QPushButton(QString::fromUtf8("色标按数据重标定"), this);
    rescaleColorBtn_->setToolTip(QString::fromUtf8("按当前可见粒子场的最小/最大值重新拉伸蓝→红色标（类似 ParaView Rescale to Data Range）"));
    connect(rescaleColorBtn_, &QPushButton::clicked, this, &VtkViewWidget::rescaleColorToDataRange);
    leftCol->addWidget(rescaleColorBtn_);
    colorRangeLabel_ = new QLabel(QString::fromUtf8("色标：蓝→红（低→高）"), this);
    colorRangeLabel_->setWordWrap(true);
    colorRangeLabel_->setStyleSheet("color:#90a4ae; font-size:11px;");
    leftCol->addWidget(colorRangeLabel_);
    syncRadiusControls();
    row->addLayout(leftCol, 0);

    vtkWidget_ = new QVTKOpenGLNativeWidget(this);
    vtkWidget_->setMinimumSize(420, 320);
    vtkWidget_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
    renderWindow_ = vtkSmartPointer<vtkGenericOpenGLRenderWindow>::New();
    renderer_ = vtkSmartPointer<vtkRenderer>::New();
    renderer_->SetBackground(0.10, 0.13, 0.17);
    renderWindow_->AddRenderer(renderer_);
    vtkWidget_->setRenderWindow(renderWindow_);

    clipPlane_ = vtkSmartPointer<vtkPlane>::New();
    clipPlane_->SetOrigin(0.0, 0.0, 0.0);
    clipPlane_->SetNormal(1.0, 0.0, 0.0);

    // Orientation axes
    vtkNew<vtkAxesActor> axes;
    axesWidget_ = vtkSmartPointer<vtkOrientationMarkerWidget>::New();
    axesWidget_->SetOutlineColor(0.9, 0.9, 0.9);
    axesWidget_->SetOrientationMarker(axes);
    axesWidget_->SetInteractor(vtkWidget_->interactor());
    axesWidget_->SetViewport(0.0, 0.0, 0.18, 0.18);
    axesWidget_->SetEnabled(1);
    axesWidget_->InteractiveOff();

    ensureLookupTable();
    ensureScalarBarAttached();

    row->addWidget(vtkWidget_, 1);
    root->addLayout(row, 1);
    setMinimumWidth(580);
}

QIcon VtkViewWidget::colorIcon(const QColor &c) const {
    QPixmap pm(14, 14);
    pm.fill(Qt::transparent);
    QPainter p(&pm);
    p.setRenderHint(QPainter::Antialiasing);
    p.setBrush(c);
    p.setPen(QPen(QColor(40, 40, 40), 1));
    p.drawRoundedRect(1, 1, 12, 12, 2, 2);
    return QIcon(pm);
}

void VtkViewWidget::setStatusHint(const QString &text) {
    if (hint_)
        hint_->setText(text);
}

void VtkViewWidget::syncRadiusControls() {
    if (radiusLabel_)
        radiusLabel_->setText(QString::fromUtf8("粒子高斯半径: %1 m").arg(particleRadius_, 0, 'f', 5));
}

void VtkViewWidget::ensureLookupTable() {
    if (lookupTable_)
        return;
    lookupTable_ = vtkSmartPointer<vtkLookupTable>::New();
    lookupTable_->SetNumberOfTableValues(256);
    // Blue (low) → red (high), ParaView-like cool-to-warm without extra modes.
    lookupTable_->SetHueRange(0.667, 0.0);
    lookupTable_->SetSaturationRange(1.0, 1.0);
    lookupTable_->SetValueRange(1.0, 1.0);
    lookupTable_->SetAlphaRange(1.0, 1.0);
    lookupTable_->Build();
}

void VtkViewWidget::ensureScalarBarAttached() {
    ensureLookupTable();
    if (!renderer_)
        return;
    if (!scalarBar_) {
        scalarBar_ = vtkSmartPointer<vtkScalarBarActor>::New();
        scalarBar_->SetLookupTable(lookupTable_);
        scalarBar_->SetTitle("field");
        scalarBar_->SetNumberOfLabels(5);
        scalarBar_->SetWidth(0.10);
        scalarBar_->SetHeight(0.55);
        scalarBar_->SetPosition(0.88, 0.22);
        scalarBar_->UnconstrainedFontSizeOn();
        if (auto *tp = scalarBar_->GetTitleTextProperty()) {
            tp->SetColor(0.92, 0.94, 0.96);
            tp->SetFontSize(12);
            tp->BoldOn();
        }
        if (auto *lp = scalarBar_->GetLabelTextProperty()) {
            lp->SetColor(0.85, 0.88, 0.90);
            lp->SetFontSize(10);
        }
        scalarBar_->SetVisibility(0);
    }
    renderer_->AddActor2D(scalarBar_);
}

QString VtkViewWidget::ensureMagnitudeArray(vtkPolyData *pd, const QString &vectorField) {
    if (!pd || vectorField.isEmpty())
        return {};
    auto *arr = pd->GetPointData()->GetArray(vectorField.toUtf8().constData());
    if (!arr)
        return {};
    if (arr->GetNumberOfComponents() <= 1)
        return vectorField;

    const QString magName = vectorField + QStringLiteral("_Magnitude");
    if (pd->GetPointData()->GetArray(magName.toUtf8().constData()))
        return magName;

    const vtkIdType n = arr->GetNumberOfTuples();
    auto mag = vtkSmartPointer<vtkFloatArray>::New();
    mag->SetName(magName.toUtf8().constData());
    mag->SetNumberOfComponents(1);
    mag->SetNumberOfTuples(n);
    const int nc = arr->GetNumberOfComponents();
    for (vtkIdType i = 0; i < n; ++i) {
        double v[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        arr->GetTuple(i, v);
        double s2 = 0.0;
        for (int c = 0; c < nc && c < 9; ++c)
            s2 += v[c] * v[c];
        mag->SetValue(i, static_cast<float>(std::sqrt(s2)));
    }
    pd->GetPointData()->AddArray(mag);
    return magName;
}

QStringList VtkViewWidget::availableParticleFields() const {
    QSet<QString> names;
    for (const auto &L : layers_) {
        if (!L.isParticle || !L.polyData)
            continue;
        auto *pd = L.polyData->GetPointData();
        if (!pd)
            continue;
        for (int i = 0; i < pd->GetNumberOfArrays(); ++i) {
            auto *a = pd->GetArray(i);
            if (!a || !a->GetName() || !*a->GetName())
                continue;
            const QString name = QString::fromUtf8(a->GetName());
            if (name.endsWith(QLatin1String("_Magnitude")))
                continue;
            if (name == QLatin1String("SortedParticle_ID") || name == QLatin1String("OriginalID") ||
                name == QLatin1String("Particle_ID") || name == QLatin1String("Indicator") ||
                name == QLatin1String("BufferIndicator"))
                continue;
            // Prefer float/double physics fields; skip integer id-like arrays.
            const int t = a->GetDataType();
            if (t == VTK_FLOAT || t == VTK_DOUBLE || a->GetNumberOfComponents() > 1)
                names.insert(name);
        }
    }
    static const QStringList kPrefer = {
        QStringLiteral("Temperature"),    QStringLiteral("Pressure"), QStringLiteral("Velocity"),
        QStringLiteral("VonMisesStress"), QStringLiteral("JouleHeat"), QStringLiteral("Density"),
        QStringLiteral("Mass"),
    };
    QStringList ordered;
    for (const auto &p : kPrefer) {
        if (names.contains(p)) {
            ordered << p;
            names.remove(p);
        }
    }
    QStringList rest = names.values();
    std::sort(rest.begin(), rest.end());
    ordered += rest;
    return ordered;
}

void VtkViewWidget::refreshColorByCombo() {
    if (!colorByCombo_)
        return;
    const QStringList fields = availableParticleFields();
    const QString keep = colorByField_;
    updatingColorByUi_ = true;
    colorByCombo_->clear();
    colorByCombo_->addItem(fieldDisplayName(QString()), QString());
    for (const auto &f : fields)
        colorByCombo_->addItem(fieldDisplayName(f), f);

    int idx = 0;
    if (!keep.isEmpty()) {
        const int found = colorByCombo_->findData(keep);
        if (found >= 0)
            idx = found;
    } else if (!fields.isEmpty()) {
        // Default to first preferred physics field when loading results.
        idx = 1;
        colorByField_ = fields.first();
    }
    colorByCombo_->setCurrentIndex(idx);
    if (idx > 0)
        colorByField_ = colorByCombo_->currentData().toString();
    updatingColorByUi_ = false;
}

void VtkViewWidget::onColorByChanged(int) {
    if (updatingColorByUi_ || !colorByCombo_)
        return;
    colorByField_ = colorByCombo_->currentData().toString();
    applyColorByToLayers();
}

void VtkViewWidget::setColorByField(const QString &fieldName) {
    colorByField_ = fieldName;
    if (colorByCombo_) {
        updatingColorByUi_ = true;
        const int found = colorByCombo_->findData(fieldName);
        if (found >= 0)
            colorByCombo_->setCurrentIndex(found);
        else if (fieldName.isEmpty())
            colorByCombo_->setCurrentIndex(0);
        updatingColorByUi_ = false;
    }
    applyColorByToLayers();
}

void VtkViewWidget::rescaleColorToDataRange() {
    if (colorByField_.isEmpty() || colorByField_ == QLatin1String("solid")) {
        setStatusHint(QString::fromUtf8("请先选择着色场，再按数据重标定色标"));
        return;
    }
    applyColorByToLayers();
    setStatusHint(QString::fromUtf8("色标已按当前数据最小/最大值重标定"));
}

void VtkViewWidget::applyColorByToLayers() {
    ensureLookupTable();
    ensureScalarBarAttached();

    const bool useScalar = !colorByField_.isEmpty() && colorByField_ != QLatin1String("solid");
    double globalMin = std::numeric_limits<double>::infinity();
    double globalMax = -std::numeric_limits<double>::infinity();
    QString activeArrayTitle;

    for (auto &L : layers_) {
        if (!L.isParticle || !L.gaussianMapper || !L.polyData)
            continue;
        auto *gmap = L.gaussianMapper.Get();
        if (!useScalar) {
            gmap->SetScalarVisibility(0);
            gmap->ScalarVisibilityOff();
            if (L.actor)
                L.actor->GetProperty()->SetColor(0.20, 0.85, 0.80);
            continue;
        }

        const QString arrName = ensureMagnitudeArray(L.polyData, colorByField_);
        if (arrName.isEmpty()) {
            gmap->ScalarVisibilityOff();
            continue;
        }
        auto *arr = L.polyData->GetPointData()->GetArray(arrName.toUtf8().constData());
        if (!arr) {
            gmap->ScalarVisibilityOff();
            continue;
        }
        double rng[2] = {0.0, 1.0};
        arr->GetRange(rng);
        if (rng[0] < globalMin)
            globalMin = rng[0];
        if (rng[1] > globalMax)
            globalMax = rng[1];
        activeArrayTitle = fieldDisplayName(colorByField_);

        L.polyData->GetPointData()->SetActiveScalars(arrName.toUtf8().constData());
        gmap->SetInputData(L.polyData);
        gmap->SetLookupTable(lookupTable_);
        gmap->SetScalarModeToUsePointFieldData();
        gmap->SelectColorArray(arrName.toUtf8().constData());
        gmap->SetColorModeToMapScalars();
        gmap->ScalarVisibilityOn();
        gmap->UseLookupTableScalarRangeOff();
        if (L.actor)
            L.actor->GetProperty()->SetColor(1.0, 1.0, 1.0);
    }

    if (useScalar && std::isfinite(globalMin) && std::isfinite(globalMax)) {
        const bool uniform = !(globalMax > globalMin + 1.0e-12 * (1.0 + std::abs(globalMin)));
        // ParaView-like: if the field is flat, keep a tiny span so the bar is readable,
        // and tell the user the data itself has no contrast.
        double showMin = globalMin;
        double showMax = globalMax;
        if (uniform) {
            const double span = std::max(1.0e-6 * (1.0 + std::abs(globalMin)), 1.0e-6);
            showMin = globalMin - 0.5 * span;
            showMax = globalMin + 0.5 * span;
        }
        lookupTable_->SetRange(showMin, showMax);
        lookupTable_->Build();
        for (auto &L : layers_) {
            if (L.isParticle && L.gaussianMapper && L.gaussianMapper->GetScalarVisibility())
                L.gaussianMapper->SetScalarRange(showMin, showMax);
        }
        if (scalarBar_) {
            const QByteArray titleBytes = activeArrayTitle.toUtf8();
            scalarBar_->SetLookupTable(lookupTable_);
            scalarBar_->SetTitle(titleBytes.constData());
            scalarBar_->SetVisibility(1);
        }
        if (colorRangeLabel_) {
            if (uniform) {
                colorRangeLabel_->setText(
                    QString::fromUtf8("场值均匀 ≈ %1（无对比度，重标定不会出现色差）")
                        .arg(globalMin, 0, 'g', 4));
            } else {
                colorRangeLabel_->setText(
                    QString::fromUtf8("色标 蓝→红  [%1 , %2]")
                        .arg(globalMin, 0, 'g', 4)
                        .arg(globalMax, 0, 'g', 4));
            }
        }
        if (uniform) {
            setStatusHint(QString::fromUtf8("%1 全场约 %2，无空间变化。等温 F0 请改看速度/压力。")
                              .arg(activeArrayTitle)
                              .arg(globalMin, 0, 'g', 4));
        } else {
            setStatusHint(QString::fromUtf8("着色: %1  [%2 , %3]（蓝低→红高）")
                              .arg(activeArrayTitle)
                              .arg(globalMin, 0, 'g', 4)
                              .arg(globalMax, 0, 'g', 4));
        }
    } else {
        if (scalarBar_)
            scalarBar_->SetVisibility(0);
        if (colorRangeLabel_)
            colorRangeLabel_->setText(QString::fromUtf8("色标：蓝→红（低→高）"));
    }
    renderNow();
}

void VtkViewWidget::nextColor(double &r, double &g, double &b) {
    const auto &c = kPalette[colorIndex_ % kPaletteN];
    r = c[0];
    g = c[1];
    b = c[2];
    ++colorIndex_;
}

void VtkViewWidget::renderNow() {
    if (renderWindow_)
        renderWindow_->Render();
}

void VtkViewWidget::applyParticleRadiusToLayers() {
    for (auto &L : layers_) {
        if (L.isParticle && L.gaussianMapper)
            L.gaussianMapper->SetScaleFactor(particleRadius_);
    }
    renderNow();
    syncRadiusControls();
}

void VtkViewWidget::applyClipToLayers() {
    for (auto &L : layers_) {
        if (!L.actor || !L.actor->GetMapper())
            continue;
        auto *mapper = L.actor->GetMapper();
        mapper->RemoveAllClippingPlanes();
        if (clipEnabled_ && clipPlane_)
            mapper->AddClippingPlane(clipPlane_);
    }
    if (clipBtn_) {
        clipBtn_->setChecked(clipEnabled_);
        clipBtn_->setText(clipEnabled_ ? QString::fromUtf8("剖切：开") : QString::fromUtf8("剖切：关"));
    }
    renderNow();
}

void VtkViewWidget::setClipEnabled(bool on) {
    clipEnabled_ = on;
    // Place clip plane at current scene center.
    if (renderer_ && clipPlane_) {
        double b[6];
        renderer_->ComputeVisiblePropBounds(b);
        clipPlane_->SetOrigin(0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3]), 0.5 * (b[4] + b[5]));
        clipPlane_->SetNormal(1.0, 0.0, 0.0);
    }
    applyClipToLayers();
    setStatusHint(on ? QString::fromUtf8("剖切已开启（X 法向）") : QString::fromUtf8("剖切已关闭"));
}

void VtkViewWidget::toggleClip() {
    setClipEnabled(!clipEnabled_);
}

void VtkViewWidget::setParticleRadius(double radiusWorld) {
    particleRadius_ = qBound(kRadiusMin, radiusWorld, kRadiusMax);
    updatingRadiusUi_ = true;
    if (radiusSpin_)
        radiusSpin_->setValue(particleRadius_);
    if (radiusSlider_)
        radiusSlider_->setValue(radiusToSlider(particleRadius_));
    updatingRadiusUi_ = false;
    applyParticleRadiusToLayers();
    emit particleRadiusChanged(particleRadius_);
}

void VtkViewWidget::fitParticleRadiusToCloud() {
    double best = 0.0;
    for (const auto &L : layers_) {
        if (!L.isParticle || !L.polyData)
            continue;
        const vtkIdType n = L.polyData->GetNumberOfPoints();
        if (n < 2)
            continue;
        double b[6];
        L.polyData->GetBounds(b);
        const double dx = std::max(0.0, b[1] - b[0]);
        const double dy = std::max(0.0, b[3] - b[2]);
        const double dz = std::max(0.0, b[5] - b[4]);
        const double thickness = std::max(dz, 0.05 * std::min(std::max(dx, 1e-12), std::max(dy, 1e-12)));
        const double vol = std::max(dx, 1e-12) * std::max(dy, 1e-12) * thickness;
        const double spacing = std::cbrt(vol / static_cast<double>(n));
        if (spacing > best)
            best = spacing;
    }
    if (best > 0.0)
        setParticleRadius(best * 0.45);
}

void VtkViewWidget::onRadiusSpinChanged(double value) {
    if (updatingRadiusUi_)
        return;
    particleRadius_ = value;
    updatingRadiusUi_ = true;
    if (radiusSlider_)
        radiusSlider_->setValue(radiusToSlider(particleRadius_));
    updatingRadiusUi_ = false;
    applyParticleRadiusToLayers();
    emit particleRadiusChanged(particleRadius_);
}

void VtkViewWidget::onRadiusSliderChanged(int value) {
    if (updatingRadiusUi_)
        return;
    particleRadius_ = sliderToRadius(value);
    updatingRadiusUi_ = true;
    if (radiusSpin_)
        radiusSpin_->setValue(particleRadius_);
    updatingRadiusUi_ = false;
    applyParticleRadiusToLayers();
    emit particleRadiusChanged(particleRadius_);
}

void VtkViewWidget::clearView() {
    layers_.clear();
    colorIndex_ = 0;
    cadOriginValid_ = false;
    cadOriginMm_[0] = cadOriginMm_[1] = cadOriginMm_[2] = 0;
    paddleMeshZMinValid_ = false;
    paddleMeshZMinM_ = 0.0;
    if (renderer_) {
        if (previewCrucibleActor_)
            renderer_->RemoveActor(previewCrucibleActor_);
        renderer_->RemoveAllViewProps();
    }
    previewCrucibleActor_ = nullptr;
    ensureScalarBarAttached();
    if (scalarBar_)
        scalarBar_->SetVisibility(0);
    rebuildLayerList();
    refreshColorByCombo();
    renderNow();
    setStatusHint(QString::fromUtf8("三维视窗 — 勾选控制显隐；剖切可切开查看内部粒子"));
    emit layersChanged();
}

void VtkViewWidget::setParametricCruciblePreview(double radiusM, double heightM, double bottomZM, bool visible) {
    previewCrucibleWanted_ = visible && radiusM > 0.0 && heightM > 0.0;
    previewRadiusM_ = radiusM;
    previewHeightM_ = heightM;
    previewBottomZM_ = bottomZM;
    if (!renderer_)
        return;
    if (previewCrucibleActor_) {
        renderer_->RemoveActor(previewCrucibleActor_);
        previewCrucibleActor_ = nullptr;
    }
    if (!previewCrucibleWanted_) {
        renderNow();
        return;
    }

    vtkNew<vtkCylinderSource> cyl;
    cyl->SetRadius(radiusM);
    cyl->SetHeight(heightM);
    cyl->SetResolution(48);
    cyl->CappingOn();
    cyl->Update();

    // vtkCylinderSource axis is +Y; rotate to +Z and place bottom at bottomZM.
    vtkNew<vtkTransform> xf;
    xf->PostMultiply();
    xf->RotateX(90.0);
    xf->Translate(0.0, 0.0, bottomZM + 0.5 * heightM);

    vtkNew<vtkTransformPolyDataFilter> tf;
    tf->SetTransform(xf);
    tf->SetInputConnection(cyl->GetOutputPort());
    tf->Update();

    vtkNew<vtkPolyDataMapper> mapper;
    mapper->SetInputConnection(tf->GetOutputPort());
    mapper->ScalarVisibilityOff();

    auto actor = vtkSmartPointer<vtkActor>::New();
    actor->SetMapper(mapper);
    actor->GetProperty()->SetColor(0.55, 0.72, 0.85);
    actor->GetProperty()->SetOpacity(0.35);
    actor->GetProperty()->SetRepresentationToSurface();
    renderer_->AddActor(actor);
    previewCrucibleActor_ = actor;
    syncPreviewCrucibleWithGeometry();
}

void VtkViewWidget::syncPreviewCrucibleWithGeometry() {
    if (!previewCrucibleActor_)
        return;
    bool anyGeom = false;
    bool anyGeomOn = false;
    for (const auto &L : layers_) {
        if (L.isParticle)
            continue;
        anyGeom = true;
        if (L.visible)
            anyGeomOn = true;
    }
    // Off in particle/post views, and whenever every assembly STL is unchecked.
    const bool show = previewCrucibleWanted_ && !previewSuppressed_ && (!anyGeom || anyGeomOn);
    previewCrucibleActor_->SetVisibility(show ? 1 : 0);
    if (renderer_)
        renderer_->ResetCameraClippingRange();
    renderNow();
}

void VtkViewWidget::setPaddleLowestPointPreview(double zMinM, bool enabled) {
    // Only shift STL assembly layers. Particle clouds already embed the height used
    // at last「生成粒子」; translating them would double-apply the offset.
    auto isPaddleLike = [](const VtkLayer &L) {
        if (L.isParticle)
            return false;
        if (L.role == QLatin1String("paddle") || L.role == QLatin1String("paddle_solver"))
            return true;
        if (L.label.contains(QLatin1String("paddle"), Qt::CaseInsensitive) ||
            L.path.contains(QLatin1String("paddle"), Qt::CaseInsensitive))
            return true;
        return false;
    };

    // Prefer solver-frame paddle mesh as the z_min reference.
    if (!paddleMeshZMinValid_) {
        for (const auto &L : layers_) {
            if (!L.actor)
                continue;
            if (L.role != QLatin1String("paddle_solver") &&
                !L.path.contains(QLatin1String("paddle_solver"), Qt::CaseInsensitive) &&
                !L.path.contains(QLatin1String("_solver_m"), Qt::CaseInsensitive))
                continue;
            double b[6];
            L.actor->GetBounds(b);
            // Bounds already include any prior Position; use mapper input if possible.
            paddleMeshZMinM_ = b[4] - L.actor->GetPosition()[2];
            paddleMeshZMinValid_ = true;
            break;
        }
        if (!paddleMeshZMinValid_) {
            for (const auto &L : layers_) {
                if (!L.actor || !isPaddleLike(L) || L.isParticle)
                    continue;
                double b[6];
                L.actor->GetBounds(b);
                paddleMeshZMinM_ = b[4] - L.actor->GetPosition()[2];
                paddleMeshZMinValid_ = true;
                break;
            }
        }
    }

    if (!enabled || !paddleMeshZMinValid_) {
        for (auto &L : layers_) {
            if (!L.actor || !isPaddleLike(L))
                continue;
            L.actor->SetPosition(0.0, 0.0, 0.0);
        }
        renderNow();
        return;
    }

    const double dz = zMinM - paddleMeshZMinM_;
    for (auto &L : layers_) {
        if (!L.actor || !isPaddleLike(L))
            continue;
        L.actor->SetPosition(0.0, 0.0, dz);
    }
    if (renderer_)
        renderer_->ResetCameraClippingRange();
    renderNow();
    setStatusHint(QString::fromUtf8("桨最低点预览 z=%1 mm（Δz=%2 mm）。"
                                    "粒子位置以「生成粒子」为准；改高度后请重新生成转子。")
                      .arg(zMinM * 1000.0, 0, 'f', 1)
                      .arg(dz * 1000.0, 0, 'f', 1));
}

void VtkViewWidget::ensureCadOriginFromBounds(const double bounds[6]) {
    // Outer-bottom axis: mid XZ, min Y (CAD +Y up).
    cadOriginMm_[0] = 0.5 * (bounds[0] + bounds[1]);
    cadOriginMm_[1] = bounds[2];
    cadOriginMm_[2] = 0.5 * (bounds[4] + bounds[5]);
    cadOriginValid_ = true;
}

void VtkViewWidget::transformCadMmYUpToSolverM(vtkPolyData *data, double ox, double oy, double oz) {
    if (!data || !data->GetPoints())
        return;
    vtkPoints *pts = data->GetPoints();
    const vtkIdType n = pts->GetNumberOfPoints();
    for (vtkIdType i = 0; i < n; ++i) {
        double p[3];
        pts->GetPoint(i, p);
        const double x = p[0] - ox;
        const double y = p[1] - oy;
        const double z = p[2] - oz;
        // (x,y,z)_cad → (x, -z, y) then mm→m
        pts->SetPoint(i, x * 1.0e-3, -z * 1.0e-3, y * 1.0e-3);
    }
    pts->Modified();
    data->Modified();
}

void VtkViewWidget::resetCamera() {
    if (!renderer_ || !renderWindow_)
        return;
    renderer_->ResetCamera();
    if (auto *cam = renderer_->GetActiveCamera()) {
        cam->Dolly(0.85);
        renderer_->ResetCameraClippingRange();
    }
    renderWindow_->Render();
}

QStringList VtkViewWidget::layerLabels() const {
    QStringList out;
    for (const auto &L : layers_)
        out << L.label;
    return out;
}

QVector<std::pair<QString, QString>> VtkViewWidget::particleLayers() const {
    QVector<std::pair<QString, QString>> out;
    for (const auto &L : layers_) {
        if (L.isParticle)
            out.push_back({L.label, L.path});
    }
    return out;
}

void VtkViewWidget::rebuildLayerList() {
    if (!layerList_)
        return;
    updatingList_ = true;
    {
        const QSignalBlocker blocker(layerList_);
        layerList_->clear();
        for (const auto &L : layers_) {
            QString text;
            if (!L.role.isEmpty() && !L.isParticle)
                text = roleDisplayName(L.role);
            else if (L.isParticle)
                text = QString::fromUtf8("粒子  ") + QFileInfo(L.path).fileName();
            else
                text = L.label;
            // Keep filename as secondary hint when role name alone is short.
            if (!L.isParticle && !L.path.isEmpty())
                text += "  " + QFileInfo(L.path).fileName();

            auto *item = new QListWidgetItem(colorIcon(L.color), text, layerList_);
            item->setFlags(item->flags() | Qt::ItemIsUserCheckable | Qt::ItemIsEnabled);
            item->setCheckState(L.visible ? Qt::Checked : Qt::Unchecked);
            item->setData(Qt::UserRole, L.id);
            item->setToolTip(L.path);
        }
    }
    updatingList_ = false;
}

bool VtkViewWidget::roleCanGenerateParticles(const QString &) {
    return false;
}
QString VtkViewWidget::roleToRelaxBody(const QString &) {
    return {};
}

QStringList VtkViewWidget::checkedRoles() const {
    QStringList roles;
    for (const auto &L : layers_) {
        if (L.visible && !L.role.isEmpty())
            roles << L.role;
    }
    return roles;
}

QStringList VtkViewWidget::selectedRelaxBodies() const {
    return {};
}

void VtkViewWidget::onLayerItemChanged(QListWidgetItem *item) {
    if (updatingList_ || !item)
        return;
    setLayerVisible(item->data(Qt::UserRole).toString(), item->checkState() == Qt::Checked);
    emit selectionForParticlesChanged();
}

void VtkViewWidget::setLayerVisible(const QString &id, bool visible) {
    for (auto &L : layers_) {
        if (L.id != id)
            continue;
        L.visible = visible;
        if (L.actor) {
            // Re-insert in case the actor was dropped during widget reparent / context reset.
            if (renderer_ && visible)
                renderer_->AddActor(L.actor);
            L.actor->SetVisibility(visible ? 1 : 0);
        }
        // Include newly shown assembly STL in near/far planes; if camera was framed
        // only on metre-scale particles while STL was still in CAD mm, old clipping
        // hid the geometry even with Visibility=1.
        if (renderer_)
            renderer_->ResetCameraClippingRange();
        if (visible)
            resetCamera(); // frame all currently visible props (particles + STL)
        else
            renderNow();
        syncPreviewCrucibleWithGeometry();
        return;
    }
}

void VtkViewWidget::setLayerVisibleByRow(int row, bool visible) {
    if (row < 0 || row >= static_cast<int>(layers_.size()))
        return;
    setLayerVisible(layers_[static_cast<size_t>(row)].id, visible);
    if (layerList_ && row < layerList_->count()) {
        updatingList_ = true;
        layerList_->item(row)->setCheckState(visible ? Qt::Checked : Qt::Unchecked);
        updatingList_ = false;
    }
}

void VtkViewWidget::syncDisplayModeButtons(QPushButton *active) {
    for (auto *b : {btnDisplayGeom_, btnDisplayParticles_, btnDisplayBoth_}) {
        if (!b)
            continue;
        const QSignalBlocker blocker(b);
        b->setChecked(b == active);
    }
}

void VtkViewWidget::showParticlesOnly() {
    syncDisplayModeButtons(btnDisplayParticles_);
    previewSuppressed_ = true;
    for (auto &L : layers_) {
        L.visible = L.isParticle;
        if (L.actor)
            L.actor->SetVisibility(L.isParticle ? 1 : 0);
    }
    rebuildLayerList();
    syncPreviewCrucibleWithGeometry();
    resetCamera();
}

void VtkViewWidget::showGeometryOnly() {
    syncDisplayModeButtons(btnDisplayGeom_);
    previewSuppressed_ = false;
    for (auto &L : layers_) {
        L.visible = !L.isParticle;
        if (L.actor)
            L.actor->SetVisibility(L.visible ? 1 : 0);
    }
    rebuildLayerList();
    syncPreviewCrucibleWithGeometry();
    resetCamera();
}

void VtkViewWidget::showGeometryAndParticles() {
    syncDisplayModeButtons(btnDisplayBoth_);
    previewSuppressed_ = false;
    for (auto &L : layers_) {
        L.visible = true;
        if (L.actor)
            L.actor->SetVisibility(1);
    }
    rebuildLayerList();
    syncPreviewCrucibleWithGeometry();
    resetCamera();
}

void VtkViewWidget::focusCameraOnParticles() {
    if (!renderer_ || !renderWindow_)
        return;
    // Keep current checklist / actor visibility; only reframe on particle bounds.
    double bounds[6] = {1, -1, 1, -1, 1, -1}; // invalid until first particle
    bool any = false;
    for (const auto &L : layers_) {
        if (!L.isParticle || !L.actor || !L.visible)
            continue;
        double b[6];
        L.actor->GetBounds(b);
        if (!any) {
            for (int i = 0; i < 6; ++i)
                bounds[i] = b[i];
            any = true;
        } else {
            bounds[0] = std::min(bounds[0], b[0]);
            bounds[1] = std::max(bounds[1], b[1]);
            bounds[2] = std::min(bounds[2], b[2]);
            bounds[3] = std::max(bounds[3], b[3]);
            bounds[4] = std::min(bounds[4], b[4]);
            bounds[5] = std::max(bounds[5], b[5]);
        }
    }
    if (!any) {
        resetCamera();
        return;
    }
    renderer_->ResetCamera(bounds);
    if (auto *cam = renderer_->GetActiveCamera()) {
        cam->Dolly(0.85);
        renderer_->ResetCameraClippingRange();
    }
    renderWindow_->Render();
}

bool VtkViewWidget::addPolyDataLayer(vtkPolyData *data, const QString &id, const QString &label, const QString &path,
                                     const QString &kind, const QString &role, double r, double g, double b,
                                     bool resetCam) {
    if (!data || data->GetNumberOfPoints() == 0)
        return false;

    for (size_t i = 0; i < layers_.size(); ++i) {
        if (layers_[i].id == id) {
            if (layers_[i].actor && renderer_)
                renderer_->RemoveActor(layers_[i].actor);
            layers_.erase(layers_.begin() + static_cast<long long>(i));
            break;
        }
    }

    const bool pointCloud = (data->GetNumberOfPolys() == 0 && data->GetNumberOfStrips() == 0 &&
                             data->GetNumberOfLines() == 0 && data->GetNumberOfPoints() > 0);
    auto owned = vtkSmartPointer<vtkPolyData>::New();
    owned->DeepCopy(data);

    auto actor = vtkSmartPointer<vtkActor>::New();
    VtkLayer layer;
    layer.id = id;
    layer.label = label.isEmpty() ? QFileInfo(path).fileName() : label;
    layer.path = path;
    layer.kind = kind;
    layer.role = role;
    layer.visible = true;
    layer.isParticle = pointCloud;
    layer.canGenerateParticles = false;
    if (!role.isEmpty() && !pointCloud) {
        const QColor rc = roleColor(role);
        layer.color = rc;
        r = rc.redF();
        g = rc.greenF();
        b = rc.blueF();
    } else if (pointCloud) {
        layer.color = QColor(40, 200, 190);
        r = 0.20;
        g = 0.85;
        b = 0.80;
    } else {
        layer.color = QColor::fromRgbF(r, g, b);
    }

    if (pointCloud) {
        vtkNew<vtkVertexGlyphFilter> verts;
        verts->SetInputData(owned);
        verts->Update();
        auto vertData = vtkSmartPointer<vtkPolyData>::New();
        vertData->DeepCopy(verts->GetOutput()); // PointData (Temperature/…) comes through VertexGlyph

        auto gmap = vtkSmartPointer<vtkPointGaussianMapper>::New();
        gmap->SetInputData(vertData);
        gmap->SetScaleFactor(qMax(particleRadius_, 1.0e-4));
        gmap->SetBoundScale(3.0f);
        gmap->SetScalarVisibility(false);
        gmap->EmissiveOn();
        actor->SetMapper(gmap);
        actor->GetProperty()->SetColor(r, g, b);
        actor->GetProperty()->SetOpacity(1.0);
        actor->GetProperty()->SetAmbient(0.35);
        actor->GetProperty()->SetDiffuse(0.85);
        layer.gaussianMapper = gmap;
        layer.polyData = vertData;
        setStatusHint(QString::fromUtf8("粒子 %1 点 — 可调高斯半径 / 剖切 / 着色场").arg(vertData->GetNumberOfPoints()));
    } else {
        vtkNew<vtkPolyDataMapper> mapper;
        mapper->SetInputData(owned);
        mapper->ScalarVisibilityOff();
        actor->SetMapper(mapper);
        actor->GetProperty()->SetColor(r, g, b);
        actor->GetProperty()->SetOpacity(0.90);
    }

    if (clipEnabled_ && clipPlane_ && actor->GetMapper())
        actor->GetMapper()->AddClippingPlane(clipPlane_);

    actor->SetVisibility(1);
    renderer_->AddActor(actor);
    layer.actor = actor;
    layers_.push_back(layer);
    rebuildLayerList();
    if (pointCloud) {
        refreshColorByCombo();
        applyColorByToLayers();
    }
    if (resetCam)
        resetCamera();
    else
        renderNow();
    emit layersChanged();
    return true;
}

bool VtkViewWidget::addStl(const QString &path, const QString &label, bool resetCam, const QString &role,
                           bool applyCadToSolverFrame) {
    if (!QFileInfo::exists(path)) {
        setStatusHint(QString::fromUtf8("STL 不存在: ") + path);
        return false;
    }
    vtkNew<vtkSTLReader> reader;
    reader->SetFileName(path.toLocal8Bit().constData());
    reader->Update();
    auto owned = vtkSmartPointer<vtkPolyData>::New();
    owned->DeepCopy(reader->GetOutput());
    if (!owned || owned->GetNumberOfPoints() == 0) {
        setStatusHint(QString::fromUtf8("STL 无几何: ") + path);
        return false;
    }

    // paddle_solver is already metres +Z; other client assembly STLs are CAD mm +Y.
    const bool skipCad = !applyCadToSolverFrame || role == QLatin1String("paddle_solver") ||
                         path.contains(QLatin1String("paddle_solver"), Qt::CaseInsensitive) ||
                         path.contains(QLatin1String("_solver_m"), Qt::CaseInsensitive);
    if (!skipCad) {
        double b[6];
        owned->GetBounds(b);
        if (role == QLatin1String("crucible") || !cadOriginValid_)
            ensureCadOriginFromBounds(b);
        transformCadMmYUpToSolverM(owned, cadOriginMm_[0], cadOriginMm_[1], cadOriginMm_[2]);
        setStatusHint(QString::fromUtf8("装配 STL 已变换到求解器坐标（mm/+Y → m/+Z）"));
    }

    double r, g, b;
    nextColor(r, g, b);
    const QString abs = QFileInfo(path).absoluteFilePath();
    const QString id = role.isEmpty() ? ("stl:" + abs) : ("role:" + role);
    const QString lab = label.isEmpty() ? QFileInfo(path).fileName() : label;
    return addPolyDataLayer(owned, id, lab, abs, "stl", role, r, g, b, resetCam);
}

bool VtkViewWidget::addVtp(const QString &path, const QString &label, bool resetCam) {
    if (!QFileInfo::exists(path)) {
        setStatusHint(QString::fromUtf8("VTP 不存在: ") + path);
        return false;
    }
    vtkNew<vtkXMLPolyDataReader> reader;
    reader->SetFileName(path.toLocal8Bit().constData());
    reader->Update();
    double r, g, b;
    nextColor(r, g, b);
    const QString abs = QFileInfo(path).absoluteFilePath();
    return addPolyDataLayer(reader->GetOutput(), "vtp:" + abs,
                            label.isEmpty() ? QFileInfo(path).fileName() : label, abs, "vtp", QString(), r, g, b,
                            resetCam);
}

bool VtkViewWidget::loadStl(const QString &path) {
    return addStl(path);
}
bool VtkViewWidget::loadVtp(const QString &path) {
    return addVtp(path);
}
