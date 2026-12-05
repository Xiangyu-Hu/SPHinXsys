#pragma once

#include <QPair>
#include <QString>
#include <QStringList>
#include <QWidget>
#include <QVector>
#include <functional>
#include <utility>

class QVTKOpenGLNativeWidget;
class vtkActor;
class vtkActor2D;
class vtkGenericOpenGLRenderWindow;
class vtkLookupTable;
class vtkPlane;
class vtkPointGaussianMapper;
class vtkPolyData;
class vtkRenderer;
class vtkScalarBarActor;
class vtkOrientationMarkerWidget;

class VtkViewWidget : public QWidget {
  Q_OBJECT
public:
  explicit VtkViewWidget(QWidget *parent = nullptr);
  ~VtkViewWidget() override;

  void clearGeometry();
  void clearParticles();
  void clearAll();

  /**
   * Load STL/VTP as solid geometry (not point cloud).
   * clientCadMm=true: STL is client CAD in mm with +Y up → scale to m and map (x,y,z)->(x,-z,y)
   * then translate XY so bounds center ≈ origin (matches solver melt frame).
   */
  /**
   * offset_* : metres in solver frame after CAD mapping.
   * absolute_tip_z: if true, offset_z_m is the desired world Z of geometry AABB zmin
   * (thermocouple tip/bottom); XY still pure translation.
   */
  void loadGeometry(const QString &path, const QString &name, double r, double g, double b, double opacity,
                    bool clientCadMm = true, double offset_x_m = 0.0, double offset_y_m = 0.0,
                    double offset_z_m = 0.0, bool absolute_tip_z = false);

  /** Load VTP/points as Gaussian particles; returns available scalar array names. */
  QStringList loadParticles(const QString &path, const QString &name);

  /**
   * Load ImageData VTI (Eulerian EM / Q background grid) as a coloured point cloud
   * so the same field combo / legend pipeline can show CurrentDensityRms / LorentzForceMag.
   */
  QStringList loadBackgroundGrid(const QString &path, const QString &name);

  /**
   * Estimate median nearest-neighbour spacing (metres).
   * By default skips display-only coil/cooling layers; prefers melt/paddle bodies when present.
   */
  double estimateParticleSpacing() const;
  double estimateParticleSpacingFor(const QStringList &name_substrings) const;
  int particleCount() const;
  /** Per loaded particle layer name → point count (visible or not). */
  QVector<QPair<QString, int>> particleCounts() const;
  int particleCountFor(const QString &name) const;

  void setGeometryVisible(const QString &name, bool visible);
  void setParticleVisible(const QString &name, bool visible);
  void setAllGeometryVisible(bool visible);
  void setAllParticlesVisible(bool visible);

  void setParticleRadius(double radius_m);
  double particleRadius() const { return particle_radius_; }

  /** empty = solid color; resetLegend=true clears manual min/max lock. */
  void setColorField(const QString &arrayName, bool resetLegend = true);
  QString colorField() const { return color_field_; }
  QStringList availableFields() const { return available_fields_; }

  void rescaleLegendToData();
  /** Lock color legend to an explicit range (e.g. all-frames min/max). */
  void setLegendRange(double min_v, double max_v);
  double legendMin() const { return legend_min_; }
  double legendMax() const { return legend_max_; }
  bool legendManual() const { return legend_manual_; }
  /**
   * Scan VTP files for global min/max of a point-data field.
   * progress(done, total) may be called periodically (including from GUI thread).
   */
  bool fieldRangeOverFiles(const QStringList &paths, const QString &field, double *min_v, double *max_v,
                           const std::function<void(int, int)> &progress = {}) const;
  void setClipEnabled(bool on);
  void setClipAxis(int axis);  // 0=X 1=Y 2=Z
  void setClipOriginFraction(double f);  // 0..1 along bounds
  /** Re-apply clip plane to currently loaded particles (keeps interior half). */
  void applyClipToLoadedParticles();

  void resetCamera();
  void render();

  QStringList geometryNames() const;
  QStringList particleNames() const;

signals:
  void fieldsChanged(const QStringList &fields);
  void particleStatsChanged(int count, double spacing_m);

private:
  struct NamedActor {
    QString name;
    vtkActor *actor = nullptr;
    vtkPolyData *poly = nullptr;  // owned ref for particles
    vtkPointGaussianMapper *gauss = nullptr;
  };

  void ensureLut();
  void applyColoring(NamedActor &a);
  void updateClipPlane();
  std::pair<double, double> dataRangeForField(const QString &field) const;

  QVTKOpenGLNativeWidget *vtk_widget_ = nullptr;
  vtkGenericOpenGLRenderWindow *window_ = nullptr;
  vtkRenderer *renderer_ = nullptr;
  vtkLookupTable *lut_ = nullptr;
  vtkScalarBarActor *scalar_bar_ = nullptr;
  vtkOrientationMarkerWidget *axes_widget_ = nullptr;
  vtkPlane *clip_plane_ = nullptr;

  QVector<NamedActor> geometry_;
  QVector<NamedActor> particles_;
  QStringList available_fields_;
  QString color_field_;
  double particle_radius_ = 0.005;
  bool clip_enabled_ = false;
  int clip_axis_ = 0;
  double clip_frac_ = 0.5;
  double legend_min_ = 0.0;
  double legend_max_ = 1.0;
  bool legend_manual_ = false;
};
