#pragma once

#include <QColor>
#include <QWidget>
#include <QString>
#include <QStringList>
#include <QVector>
#include <utility>
#include <vector>

#include <vtkSmartPointer.h>

class QVTKOpenGLNativeWidget;
class QLabel;
class QListWidget;
class QListWidgetItem;
class QDoubleSpinBox;
class QSlider;
class QPushButton;
class QComboBox;
class vtkRenderer;
class vtkGenericOpenGLRenderWindow;
class vtkActor;
class vtkPolyData;
class vtkPointGaussianMapper;
class vtkPlane;
class vtkOrientationMarkerWidget;
class vtkLookupTable;
class vtkScalarBarActor;

struct VtkLayer {
    QString id;
    QString label;
    QString path;
    QString kind; // stl / vtp
    QString role;
    QColor color{180, 180, 180};
    bool visible = true;
    bool isParticle = false;
    bool canGenerateParticles = false;
    vtkSmartPointer<vtkActor> actor;
    vtkSmartPointer<vtkPointGaussianMapper> gaussianMapper;
    vtkSmartPointer<vtkPolyData> polyData; // particle cloud used by mapper
};

class VtkViewWidget : public QWidget {
    Q_OBJECT
public:
    explicit VtkViewWidget(QWidget *parent = nullptr);

    /**
     * Load assembly STL. Client CAD STLs are mm +Y-up; set applyCadToSolverFrame to map
     * into solver metres +Z-up: translate crucible outer-bottom axis to origin, then
     * (x,y,z)->(x,-z,y)/1000. Skip for already-solver meshes (e.g. paddle_solver).
     */
    bool addStl(const QString &path, const QString &label = QString(), bool resetCam = true,
                const QString &role = QString(), bool applyCadToSolverFrame = true);
    bool addVtp(const QString &path, const QString &label = QString(), bool resetCam = true);
    bool loadStl(const QString &path);
    bool loadVtp(const QString &path);

    void setLayerVisible(const QString &id, bool visible);
    void setLayerVisibleByRow(int row, bool visible);
    void showParticlesOnly();
    void showGeometryOnly();
    void showGeometryAndParticles();
    /** Frame camera on particle layers without unchecking / hiding assembly STL. */
    void focusCameraOnParticles();
    void clearView();
    void resetCamera();
    void setStatusHint(const QString &text);
    /**
     * Preview melt cylinder in solver frame (metres, +Z up).
     * Used when UI geometry mode is parametric; does not replace assembly STL.
     */
    void setParametricCruciblePreview(double radiusM, double heightM, double bottomZM, bool visible);
    /**
     * Translate paddle / paddle_solver (and rotor-like particle clouds) so the mesh
     * lowest point sits at zMinM. Records native mesh z_min on first call after load.
     */
    void setPaddleLowestPointPreview(double zMinM, bool enabled);
    void setParticleRadius(double radiusWorld);
    double particleRadius() const { return particleRadius_; }
    /** Pick a gaussian radius from the loaded cloud so a unit-square or millimetre case stays visible. */
    void fitParticleRadiusToCloud();
    int layerCount() const { return static_cast<int>(layers_.size()); }
    QStringList layerLabels() const;
    QStringList checkedRoles() const;
    QStringList selectedRelaxBodies() const;
    QVector<std::pair<QString, QString>> particleLayers() const; // label, path

    /** Color particles by PointData field (empty / "solid" = flat cyan). Vectors use magnitude. */
    void setColorByField(const QString &fieldName);
    QString colorByField() const { return colorByField_; }
    QStringList availableParticleFields() const;
    /** Recompute LUT from current visible particle data range (ParaView-like Rescale to Data Range). */
    void rescaleColorToDataRange();

    void setClipEnabled(bool on);
    bool clipEnabled() const { return clipEnabled_; }

    static QString roleDisplayName(const QString &role);
    static QColor roleColor(const QString &role);
    static QString fieldDisplayName(const QString &field);

signals:
    void layersChanged();
    void particleRadiusChanged(double radius);
    void selectionForParticlesChanged();

public slots:
    void toggleClip();

private slots:
    void onLayerItemChanged(QListWidgetItem *item);
    void onRadiusSpinChanged(double value);
    void onRadiusSliderChanged(int value);
    void onColorByChanged(int index);

private:
    bool addPolyDataLayer(vtkPolyData *data, const QString &id, const QString &label, const QString &path,
                          const QString &kind, const QString &role, double r, double g, double b, bool resetCam);
    static bool roleCanGenerateParticles(const QString &role);
    static QString roleToRelaxBody(const QString &role);
    void rebuildLayerList();
    void renderNow();
    void nextColor(double &r, double &g, double &b);
    void applyParticleRadiusToLayers();
    void applyClipToLayers();
    void syncRadiusControls();
    void refreshColorByCombo();
    void applyColorByToLayers();
    void ensureLookupTable();
    void ensureScalarBarAttached();
    static QString ensureMagnitudeArray(vtkPolyData *pd, const QString &vectorField);
    QIcon colorIcon(const QColor &c) const;
    /** Client CAD: origin at crucible outer-bottom axis (mm); set when crucible STL loads. */
    void ensureCadOriginFromBounds(const double bounds[6]);
    static void transformCadMmYUpToSolverM(vtkPolyData *data, double ox, double oy, double oz);
    void syncPreviewCrucibleWithGeometry();
    void syncDisplayModeButtons(QPushButton *active);

    QVTKOpenGLNativeWidget *vtkWidget_ = nullptr;
    QLabel *hint_ = nullptr;
    QListWidget *layerList_ = nullptr;
    QPushButton *btnDisplayGeom_ = nullptr;
    QPushButton *btnDisplayParticles_ = nullptr;
    QPushButton *btnDisplayBoth_ = nullptr;
    QDoubleSpinBox *radiusSpin_ = nullptr;
    QSlider *radiusSlider_ = nullptr;
    QLabel *radiusLabel_ = nullptr;
    QPushButton *clipBtn_ = nullptr;
    QLabel *colorByLabel_ = nullptr;
    QComboBox *colorByCombo_ = nullptr;
    QPushButton *rescaleColorBtn_ = nullptr;
    QLabel *colorRangeLabel_ = nullptr;
    vtkSmartPointer<vtkGenericOpenGLRenderWindow> renderWindow_;
    vtkSmartPointer<vtkRenderer> renderer_;
    vtkSmartPointer<vtkPlane> clipPlane_;
    vtkSmartPointer<vtkOrientationMarkerWidget> axesWidget_;
    vtkSmartPointer<vtkLookupTable> lookupTable_;
    vtkSmartPointer<vtkScalarBarActor> scalarBar_;
    std::vector<VtkLayer> layers_;
    int colorIndex_ = 0;
    bool updatingList_ = false;
    bool updatingRadiusUi_ = false;
    bool updatingColorByUi_ = false;
    bool clipEnabled_ = false;
    double particleRadius_ = 0.0025;
    QString colorByField_; // empty = solid
    bool cadOriginValid_ = false;
    double cadOriginMm_[3] = {0, 0, 0};
    vtkSmartPointer<vtkActor> previewCrucibleActor_;
    bool previewCrucibleWanted_ = false;
    /** Particle / post views must not keep the melt cylinder on screen. */
    bool previewSuppressed_ = false;
    double previewRadiusM_ = 0.0;
    double previewHeightM_ = 0.0;
    double previewBottomZM_ = 0.0;
    bool paddleMeshZMinValid_ = false;
    double paddleMeshZMinM_ = 0.0;
};
