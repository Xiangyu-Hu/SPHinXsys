#include "VtkViewWidget.h"
#include <vector>

#include <QFileInfo>
#include <QVTKOpenGLNativeWidget.h>
#include <QVBoxLayout>

#include <vtkActor.h>
#include <vtkAxesActor.h>
#include <vtkClipPolyData.h>
#include <vtkDataArray.h>
#include <vtkGenericOpenGLRenderWindow.h>
#include <vtkIdList.h>
#include <vtkLookupTable.h>
#include <vtkOrientationMarkerWidget.h>
#include <vtkPlane.h>
#include <vtkPointData.h>
#include <vtkPointGaussianMapper.h>
#include <vtkPointLocator.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkProperty.h>
#include <vtkRenderer.h>
#include <vtkScalarBarActor.h>
#include <vtkSmartPointer.h>
#include <vtkSTLReader.h>
#include <vtkTextProperty.h>
#include <vtkTransform.h>
#include <vtkTransformPolyDataFilter.h>
#include <vtkCellArray.h>
#include <vtkDoubleArray.h>
#include <vtkImageData.h>
#include <vtkPoints.h>
#include <vtkVertex.h>
#include <vtkXMLImageDataReader.h>
#include <vtkXMLPolyDataReader.h>

#include <algorithm>
#include <cmath>

namespace {
vtkSmartPointer<vtkPolyData> readPoly(const QString &path) {
  if (path.endsWith(QStringLiteral(".vtp"), Qt::CaseInsensitive)) {
    auto reader = vtkSmartPointer<vtkXMLPolyDataReader>::New();
    reader->SetFileName(path.toUtf8().constData());
    reader->Update();
    auto *out = reader->GetOutput();
    if (!out) return nullptr;
    auto copy = vtkSmartPointer<vtkPolyData>::New();
    copy->DeepCopy(out);
    return copy;
  }
  auto reader = vtkSmartPointer<vtkSTLReader>::New();
  reader->SetFileName(path.toUtf8().constData());
  reader->Update();
  auto *out = reader->GetOutput();
  if (!out) return nullptr;
  auto copy = vtkSmartPointer<vtkPolyData>::New();
  copy->DeepCopy(out);
  return copy;
}
}  // namespace

VtkViewWidget::VtkViewWidget(QWidget *parent) : QWidget(parent) {
  auto *layout = new QVBoxLayout(this);
  layout->setContentsMargins(0, 0, 0, 0);
  vtk_widget_ = new QVTKOpenGLNativeWidget(this);
  layout->addWidget(vtk_widget_);

  window_ = vtkGenericOpenGLRenderWindow::New();
  vtk_widget_->setRenderWindow(window_);
  renderer_ = vtkRenderer::New();
  renderer_->SetBackground(0.0, 0.0, 0.0);  // match Windows black viewport
  // Avoid depth-peeling with PointGaussian (can hard-crash some GL drivers).
  renderer_->SetUseDepthPeeling(0);
  window_->AddRenderer(renderer_);

  ensureLut();
  scalar_bar_ = vtkScalarBarActor::New();
  scalar_bar_->SetLookupTable(lut_);
  scalar_bar_->SetTitle(" ");
  scalar_bar_->SetNumberOfLabels(5);
  scalar_bar_->SetWidth(0.08);
  scalar_bar_->SetHeight(0.55);
  scalar_bar_->SetPosition(0.90, 0.20);
  scalar_bar_->GetLabelTextProperty()->SetColor(1, 1, 1);
  scalar_bar_->GetTitleTextProperty()->SetColor(1, 1, 1);
  scalar_bar_->SetVisibility(0);
  renderer_->AddActor2D(scalar_bar_);

  auto axes = vtkSmartPointer<vtkAxesActor>::New();
  axes_widget_ = vtkOrientationMarkerWidget::New();
  axes_widget_->SetOrientationMarker(axes);
  axes_widget_->SetInteractor(vtk_widget_->interactor());
  axes_widget_->SetViewport(0.0, 0.0, 0.18, 0.18);
  axes_widget_->SetEnabled(1);
  axes_widget_->InteractiveOff();

  clip_plane_ = vtkPlane::New();
  clip_plane_->SetNormal(1, 0, 0);
  clip_plane_->SetOrigin(0, 0, 0);
}

VtkViewWidget::~VtkViewWidget() {
  clearAll();
  if (axes_widget_) {
    axes_widget_->SetEnabled(0);
    axes_widget_->Delete();
  }
  if (scalar_bar_) {
    renderer_->RemoveActor2D(scalar_bar_);
    scalar_bar_->Delete();
  }
  if (lut_) lut_->Delete();
  if (clip_plane_) clip_plane_->Delete();
  if (renderer_) {
    window_->RemoveRenderer(renderer_);
    renderer_->Delete();
  }
  if (window_) window_->Delete();
}

void VtkViewWidget::ensureLut() {
  if (lut_) return;
  lut_ = vtkLookupTable::New();
  lut_->SetHueRange(0.667, 0.0);  // blue -> red
  lut_->SetSaturationRange(1.0, 1.0);
  lut_->SetValueRange(1.0, 1.0);
  lut_->SetNumberOfTableValues(1024);
  lut_->SetRampToLinear();
  lut_->Build();
}

void VtkViewWidget::clearGeometry() {
  for (auto &a : geometry_) {
    if (a.actor) {
      renderer_->RemoveActor(a.actor);
      a.actor->Delete();
    }
    if (a.poly) a.poly->Delete();
  }
  geometry_.clear();
  render();
}

void VtkViewWidget::clearParticles() {
  for (auto &a : particles_) {
    if (a.actor) {
      renderer_->RemoveActor(a.actor);
      a.actor->Delete();
    }
    if (a.poly) a.poly->Delete();
    // gauss owned by actor mapper; deleted with actor
  }
  particles_.clear();
  available_fields_.clear();
  color_field_.clear();
  if (scalar_bar_) scalar_bar_->SetVisibility(0);
  emit fieldsChanged(available_fields_);
  render();
}

void VtkViewWidget::clearAll() {
  clearParticles();
  clearGeometry();
}

void VtkViewWidget::loadGeometry(const QString &path, const QString &name, double r, double g, double b,
                                 double opacity, bool clientCadMm, double offset_x_m, double offset_y_m,
                                 double offset_z_m, bool absolute_tip_z) {
  if (path.isEmpty()) return;
  auto poly = readPoly(path);
  if (!poly) return;

  vtkSmartPointer<vtkPolyData> shaped = poly;
  const QString lower = path.toLower();
  const bool looks_meter_stl =
      lower.contains(QStringLiteral("_m.stl")) || lower.contains(QStringLiteral("solver_m")) ||
      lower.contains(QStringLiteral("_solver."));
  if (clientCadMm && path.endsWith(QStringLiteral(".stl"), Qt::CaseInsensitive) && !looks_meter_stl) {
    // mm +Y-up CAD → metre +Z-up solver frame used by OPHELIE particles
    double b0[6];
    poly->GetBounds(b0);
    // Heuristic: if AABB already looks like metres (span < 5), skip mm scale
    const double span = std::max({b0[1] - b0[0], b0[3] - b0[2], b0[5] - b0[4]});
    const bool already_metres = span > 0 && span < 5.0;
    const double cx = 0.5 * (b0[0] + b0[1]);
    const double cy = 0.5 * (b0[2] + b0[3]);
    const double cz = 0.5 * (b0[4] + b0[5]);
    auto tf = vtkSmartPointer<vtkTransform>::New();
    tf->PostMultiply();
    if (already_metres) {
      // Already metre +Z-up solver CAD; only center XY
      tf->Translate(-cx, -cy, 0.0);
    } else {
      tf->Translate(-cx, -b0[2], -cz);  // CAD bottom center → origin
      tf->Scale(0.001, 0.001, 0.001);  // mm → m
      tf->RotateX(90.0);               // +Y up → +Z up: (x,y,z)->(x,-z,y)
    }

    auto filter = vtkSmartPointer<vtkTransformPolyDataFilter>::New();
    filter->SetTransform(tf);
    filter->SetInputData(poly);
    filter->Update();
    shaped = vtkSmartPointer<vtkPolyData>::New();
    shaped->DeepCopy(filter->GetOutput());
  }

  {
    double dx = offset_x_m;
    double dy = offset_y_m;
    double dz = offset_z_m;
    if (absolute_tip_z) {
      double b1[6];
      shaped->GetBounds(b1);
      const double zmin = b1[4];
      dz = offset_z_m - zmin;  // place AABB bottom (tip) at absolute Z
    }
    if (dx != 0.0 || dy != 0.0 || dz != 0.0) {
      auto tf2 = vtkSmartPointer<vtkTransform>::New();
      tf2->PostMultiply();
      tf2->Translate(dx, dy, dz);
      auto filter2 = vtkSmartPointer<vtkTransformPolyDataFilter>::New();
      filter2->SetTransform(tf2);
      filter2->SetInputData(shaped);
      filter2->Update();
      shaped = vtkSmartPointer<vtkPolyData>::New();
      shaped->DeepCopy(filter2->GetOutput());
    }
  }

  vtkPolyData *raw = shaped;
  raw->Register(nullptr);

  auto mapper = vtkSmartPointer<vtkPolyDataMapper>::New();
  if (clip_enabled_) {
    auto clip = vtkSmartPointer<vtkClipPolyData>::New();
    clip->SetInputData(raw);
    clip->SetClipFunction(clip_plane_);
    clip->Update();
    mapper->SetInputConnection(clip->GetOutputPort());
  } else {
    mapper->SetInputData(raw);
  }
  mapper->ScalarVisibilityOff();

  auto *actor = vtkActor::New();
  actor->SetMapper(mapper);
  actor->GetProperty()->SetColor(r, g, b);
  actor->GetProperty()->SetOpacity(opacity);
  renderer_->AddActor(actor);
  geometry_.push_back({name, actor, raw, nullptr});
  render();
}

QStringList VtkViewWidget::loadBackgroundGrid(const QString &path, const QString &name) {
  QStringList fields;
  if (path.isEmpty()) return fields;
  auto reader = vtkSmartPointer<vtkXMLImageDataReader>::New();
  reader->SetFileName(path.toUtf8().constData());
  reader->Update();
  vtkImageData *img = reader->GetOutput();
  if (!img) return fields;

  int dims[3] = {0, 0, 0};
  img->GetDimensions(dims);
  double spacing[3] = {1, 1, 1};
  double origin[3] = {0, 0, 0};
  img->GetSpacing(spacing);
  img->GetOrigin(origin);
  const vtkIdType n_all = static_cast<vtkIdType>(dims[0]) * dims[1] * dims[2];
  // Subsample very large grids for interactive display (keep ≤ ~250k points).
  int stride = 1;
  while (n_all / (stride * stride * stride) > 250000 && stride < 8) ++stride;

  auto points = vtkSmartPointer<vtkPoints>::New();
  auto verts = vtkSmartPointer<vtkCellArray>::New();
  auto poly = vtkSmartPointer<vtkPolyData>::New();

  vtkPointData *ipd = img->GetPointData();
  const int narr = ipd ? ipd->GetNumberOfArrays() : 0;
  std::vector<vtkDataArray *> src_arrs;
  std::vector<vtkSmartPointer<vtkDoubleArray>> out_arrs;
  src_arrs.reserve(static_cast<size_t>(narr));
  out_arrs.reserve(static_cast<size_t>(narr));
  for (int a = 0; a < narr; ++a) {
    vtkDataArray *src = ipd->GetArray(a);
    if (!src || !src->GetName()) continue;
    auto dst = vtkSmartPointer<vtkDoubleArray>::New();
    dst->SetName(src->GetName());
    dst->SetNumberOfComponents(src->GetNumberOfComponents());
    src_arrs.push_back(src);
    out_arrs.push_back(dst);
    fields << QString::fromUtf8(src->GetName());
  }

  vtkIdType pid = 0;
  for (int k = 0; k < dims[2]; k += stride) {
    for (int j = 0; j < dims[1]; j += stride) {
      for (int i = 0; i < dims[0]; i += stride) {
        const vtkIdType img_id = i + dims[0] * (j + dims[1] * static_cast<vtkIdType>(k));
        points->InsertNextPoint(origin[0] + i * spacing[0], origin[1] + j * spacing[1],
                                origin[2] + k * spacing[2]);
        verts->InsertNextCell(1);
        verts->InsertCellPoint(pid);
        for (size_t ai = 0; ai < out_arrs.size(); ++ai) {
          vtkDataArray *src = src_arrs[ai];
          const int nc = src->GetNumberOfComponents();
          for (int c = 0; c < nc; ++c) out_arrs[ai]->InsertNextValue(src->GetComponent(img_id, c));
        }
        ++pid;
      }
    }
  }
  poly->SetPoints(points);
  poly->SetVerts(verts);
  for (auto &a : out_arrs) poly->GetPointData()->AddArray(a);

  vtkPolyData *raw = poly;
  raw->Register(nullptr);

  auto *gauss = vtkPointGaussianMapper::New();
  gauss->SetInputData(raw);
  gauss->SetScaleArray(nullptr);
  gauss->SetScaleFactor(std::max(particle_radius_, spacing[0] * 0.6));
  gauss->SetTriangleScale(3.0f);
  gauss->EmissiveOff();

  auto *actor = vtkActor::New();
  actor->SetMapper(gauss);
  actor->GetProperty()->SetColor(0.9, 0.75, 0.45);
  actor->GetProperty()->SetOpacity(1.0);
  renderer_->AddActor(actor);
  particles_.push_back({name.isEmpty() ? QFileInfo(path).fileName() : name, actor, raw, gauss});

  for (const auto &f : fields) {
    if (!available_fields_.contains(f)) available_fields_ << f;
  }
  applyColoring(particles_.back());
  emit fieldsChanged(available_fields_);
  emit particleStatsChanged(particleCount(), estimateParticleSpacing());
  render();
  return fields;
}

QStringList VtkViewWidget::loadParticles(const QString &path, const QString &name) {
  QStringList fields;
  if (path.isEmpty()) return fields;
  // VTI background grids use the dedicated path.
  if (path.endsWith(QStringLiteral(".vti"), Qt::CaseInsensitive))
    return loadBackgroundGrid(path, name);
  auto poly = readPoly(path);
  if (!poly) return fields;

  vtkPolyData *raw = poly;
  raw->Register(nullptr);

  auto *pd = raw->GetPointData();
  if (pd) {
    for (int i = 0; i < pd->GetNumberOfArrays(); ++i) {
      const char *n = pd->GetArrayName(i);
      if (n && pd->GetArray(i) && pd->GetArray(i)->GetNumberOfComponents() >= 1) {
        fields << QString::fromUtf8(n);
      }
    }
  }

  auto *gauss = vtkPointGaussianMapper::New();
  gauss->SetInputData(raw);
  gauss->SetScaleArray(nullptr);
  gauss->SetScaleFactor(particle_radius_);
  // Soft Gaussian splat (ParaView-like): triangle covers ~3σ so opacity falls off smoothly.
  gauss->SetTriangleScale(3.0f);
  gauss->EmissiveOff();

  auto *actor = vtkActor::New();
  actor->SetMapper(gauss);
  actor->GetProperty()->SetColor(0.85, 0.88, 0.95);
  actor->GetProperty()->SetOpacity(1.0);
  renderer_->AddActor(actor);
  particles_.push_back({name, actor, raw, gauss});

  for (const auto &f : fields) {
    if (!available_fields_.contains(f)) available_fields_ << f;
  }
  applyColoring(particles_.back());
  emit fieldsChanged(available_fields_);
  emit particleStatsChanged(particleCount(), estimateParticleSpacing());
  render();
  return fields;
}

int VtkViewWidget::particleCount() const {
  int n = 0;
  for (const auto &a : particles_) {
    if (a.poly) n += static_cast<int>(a.poly->GetNumberOfPoints());
  }
  return n;
}

QVector<QPair<QString, int>> VtkViewWidget::particleCounts() const {
  QVector<QPair<QString, int>> out;
  out.reserve(particles_.size());
  for (const auto &a : particles_) {
    const int n = a.poly ? static_cast<int>(a.poly->GetNumberOfPoints()) : 0;
    out.push_back({a.name, n});
  }
  return out;
}

int VtkViewWidget::particleCountFor(const QString &name) const {
  for (const auto &a : particles_) {
    if (a.name == name && a.poly) return static_cast<int>(a.poly->GetNumberOfPoints());
  }
  return 0;
}

namespace {
bool isCoilOrCoolingName(const QString &name) {
  const QString l = name.toLower();
  return l.contains(QStringLiteral("coil")) || l.contains(QStringLiteral("cooling")) ||
         l.contains(QStringLiteral("display_coil")) || l.contains(QStringLiteral("display_cooling"));
}
bool isMeltOrPaddleName(const QString &name) {
  const QString l = name.toLower();
  return l.contains(QStringLiteral("glass")) || l.contains(QStringLiteral("melt")) ||
         l.contains(QStringLiteral("rotor")) || l.contains(QStringLiteral("paddle")) ||
         l.contains(QStringLiteral("wallboundary")) || l.contains(QStringLiteral("wall"));
}
}  // namespace

double VtkViewWidget::estimateParticleSpacingFor(const QStringList &name_substrings) const {
  std::vector<double> dists;
  for (const auto &a : particles_) {
    if (!a.poly) continue;
    if (!name_substrings.isEmpty()) {
      bool hit = false;
      const QString l = a.name.toLower();
      for (const auto &s : name_substrings) {
        if (l.contains(s.toLower())) {
          hit = true;
          break;
        }
      }
      if (!hit) continue;
    }
    const vtkIdType n = a.poly->GetNumberOfPoints();
    if (n < 2) continue;
    auto locator = vtkSmartPointer<vtkPointLocator>::New();
    locator->SetDataSet(a.poly);
    locator->BuildLocator();
    const vtkIdType stride = std::max<vtkIdType>(1, n / 400);
    double pt[3];
    for (vtkIdType i = 0; i < n; i += stride) {
      a.poly->GetPoint(i, pt);
      auto ids = vtkSmartPointer<vtkIdList>::New();
      locator->FindClosestNPoints(2, pt, ids);
      if (ids->GetNumberOfIds() < 2) continue;
      double q[3];
      a.poly->GetPoint(ids->GetId(1), q);
      const double d = std::sqrt((pt[0] - q[0]) * (pt[0] - q[0]) + (pt[1] - q[1]) * (pt[1] - q[1]) +
                                 (pt[2] - q[2]) * (pt[2] - q[2]));
      if (d > 1e-12) dists.push_back(d);
    }
  }
  if (dists.empty()) return 0.0;
  std::nth_element(dists.begin(), dists.begin() + dists.size() / 2, dists.end());
  return dists[dists.size() / 2];
}

double VtkViewWidget::estimateParticleSpacing() const {
  // Prefer GlassBody/melt only for "vs UI dp" checks; never mix coil/cooling display layers.
  // Rotor/wall may use adaptation ratios and must not pull the melt spacing median.
  std::vector<const NamedActor *> melt_only;
  std::vector<const NamedActor *> preferred;
  std::vector<const NamedActor *> fallback;
  for (const auto &a : particles_) {
    if (!a.poly) continue;
    if (isCoilOrCoolingName(a.name)) continue;
    const QString l = a.name.toLower();
    if (l.contains(QStringLiteral("glass")) || l.contains(QStringLiteral("melt")))
      melt_only.push_back(&a);
    else if (isMeltOrPaddleName(a.name))
      preferred.push_back(&a);
    else
      fallback.push_back(&a);
  }
  const auto &use = !melt_only.empty() ? melt_only : (!preferred.empty() ? preferred : fallback);
  if (use.empty()) return 0.0;
  QStringList names;
  for (const auto *a : use) names << a->name;
  // Reuse filtered loop via substring match on exact names
  std::vector<double> dists;
  for (const auto *ap : use) {
    const auto &a = *ap;
    const vtkIdType n = a.poly->GetNumberOfPoints();
    if (n < 2) continue;
    auto locator = vtkSmartPointer<vtkPointLocator>::New();
    locator->SetDataSet(a.poly);
    locator->BuildLocator();
    const vtkIdType stride = std::max<vtkIdType>(1, n / 400);
    double pt[3];
    for (vtkIdType i = 0; i < n; i += stride) {
      a.poly->GetPoint(i, pt);
      auto ids = vtkSmartPointer<vtkIdList>::New();
      locator->FindClosestNPoints(2, pt, ids);
      if (ids->GetNumberOfIds() < 2) continue;
      double q[3];
      a.poly->GetPoint(ids->GetId(1), q);
      const double d = std::sqrt((pt[0] - q[0]) * (pt[0] - q[0]) + (pt[1] - q[1]) * (pt[1] - q[1]) +
                                 (pt[2] - q[2]) * (pt[2] - q[2]));
      if (d > 1e-12) dists.push_back(d);
    }
  }
  if (dists.empty()) return 0.0;
  std::nth_element(dists.begin(), dists.begin() + dists.size() / 2, dists.end());
  return dists[dists.size() / 2];
}

void VtkViewWidget::applyColoring(NamedActor &a) {
  if (!a.gauss || !a.poly) return;
  if (color_field_.isEmpty()) {
    a.gauss->ScalarVisibilityOff();
    if (scalar_bar_) scalar_bar_->SetVisibility(0);
    return;
  }
  auto *arr = a.poly->GetPointData()->GetArray(color_field_.toUtf8().constData());
  if (!arr) {
    a.gauss->ScalarVisibilityOff();
    return;
  }
  a.poly->GetPointData()->SetActiveScalars(color_field_.toUtf8().constData());
  double range[2];
  if (legend_manual_) {
    range[0] = legend_min_;
    range[1] = legend_max_;
  } else {
    arr->GetRange(range);
    // Uniform field (e.g. isothermal first frame): do NOT fall back to [0,1]
    // which paints physical T~1273 as solid red.
    if (!(range[1] > range[0])) {
      const double v = range[0];
      const double pad = std::max(1.0, std::abs(v) * 0.01);
      range[0] = v - pad;
      range[1] = v + pad;
    }
    legend_min_ = range[0];
    legend_max_ = range[1];
  }
  if (!(range[1] > range[0])) {
    const double v = 0.5 * (range[0] + range[1]);
    const double pad = std::max(1.0, std::abs(v) * 0.01);
    range[0] = v - pad;
    range[1] = v + pad;
  }
  lut_->SetRange(range);
  lut_->Build();
  // PointGaussianMapper: keep coloring path simple — InterpolateScalarsBeforeMapping /
  // aggressive color-mode toggles have hard-crashed on large GlassBody VTPs.
  a.gauss->SetLookupTable(lut_);
  a.gauss->SetScalarModeToUsePointFieldData();
  a.gauss->SelectColorArray(color_field_.toUtf8().constData());
  a.gauss->SetScalarRange(range[0], range[1]);
  a.gauss->ScalarVisibilityOn();
  a.gauss->Modified();
  if (scalar_bar_) {
    scalar_bar_->SetLookupTable(lut_);
    scalar_bar_->SetTitle(color_field_.toUtf8().constData());
    scalar_bar_->SetVisibility(1);
  }
}

void VtkViewWidget::setGeometryVisible(const QString &name, bool visible) {
  for (auto &a : geometry_) {
    if (a.name == name && a.actor) a.actor->SetVisibility(visible ? 1 : 0);
  }
  render();
}

void VtkViewWidget::setParticleVisible(const QString &name, bool visible) {
  for (auto &a : particles_) {
    if (a.name == name && a.actor) a.actor->SetVisibility(visible ? 1 : 0);
  }
  render();
}

void VtkViewWidget::setAllGeometryVisible(bool visible) {
  for (auto &a : geometry_) {
    if (a.actor) a.actor->SetVisibility(visible ? 1 : 0);
  }
  render();
}

void VtkViewWidget::setAllParticlesVisible(bool visible) {
  for (auto &a : particles_) {
    if (a.actor) a.actor->SetVisibility(visible ? 1 : 0);
  }
  render();
}

void VtkViewWidget::setParticleRadius(double radius_m) {
  particle_radius_ = std::max(1e-5, radius_m);
  for (auto &a : particles_) {
    if (!a.gauss) continue;
    // Ensure ScaleFactor controls splat size for every body (incl. display-only).
    a.gauss->SetScaleArray(nullptr);
    a.gauss->SetScaleFactor(particle_radius_);
    a.gauss->SetTriangleScale(3.0f);
    a.gauss->EmissiveOff();
    a.gauss->Modified();
    if (a.actor) a.actor->Modified();
  }
  render();
}

void VtkViewWidget::setColorField(const QString &arrayName, bool resetLegend) {
  color_field_ = arrayName;
  if (resetLegend) legend_manual_ = false;
  for (auto &a : particles_) applyColoring(a);
  render();
}

void VtkViewWidget::rescaleLegendToData() {
  legend_manual_ = false;
  if (!color_field_.isEmpty()) {
    const auto rg = dataRangeForField(color_field_);
    legend_min_ = rg.first;
    legend_max_ = rg.second;
    if (!(legend_max_ > legend_min_)) {
      const double v = legend_min_;
      const double pad = std::max(1.0, std::abs(v) * 0.01);
      legend_min_ = v - pad;
      legend_max_ = v + pad;
    }
  }
  for (auto &a : particles_) applyColoring(a);
  render();
}

void VtkViewWidget::setLegendRange(double min_v, double max_v) {
  legend_manual_ = true;
  legend_min_ = min_v;
  legend_max_ = max_v;
  if (legend_min_ >= legend_max_) {
    legend_max_ = legend_min_ + 1.0;
  }
  for (auto &a : particles_) applyColoring(a);
  render();
}

bool VtkViewWidget::fieldRangeOverFiles(const QStringList &paths, const QString &field, double *min_v,
                                        double *max_v, const std::function<void(int, int)> &progress) const {
  if (!min_v || !max_v || field.isEmpty() || paths.isEmpty()) return false;
  double gmin = 1e300, gmax = -1e300;
  bool any = false;
  const int total = paths.size();
  int i = 0;
  for (const auto &fp : paths) {
    const QString base = QFileInfo(fp).fileName().toLower();
    // Skip domain/debug dumps that pollute global color range.
    if (base.contains(QStringLiteral("shapesph")) || base.contains(QStringLiteral("domain"))) {
      ++i;
      if (progress) progress(i, total);
      continue;
    }
    auto reader = vtkSmartPointer<vtkXMLPolyDataReader>::New();
    reader->SetFileName(fp.toUtf8().constData());
    reader->Update();
    vtkPolyData *poly = reader->GetOutput();
    if (poly && poly->GetPointData()) {
      auto *arr = poly->GetPointData()->GetArray(field.toUtf8().constData());
      if (arr && arr->GetNumberOfTuples() > 0) {
        double rg[2];
        arr->GetRange(rg);
        // Ignore empty/degenerate single-point noise unless it is the only data.
        gmin = std::min(gmin, rg[0]);
        gmax = std::max(gmax, rg[1]);
        any = true;
      }
    }
    ++i;
    if (progress) progress(i, total);
  }
  if (!any) return false;
  if (!(gmax > gmin)) {
    const double v = gmin;
    const double pad = std::max(1.0, std::abs(v) * 0.01);
    gmin = v - pad;
    gmax = v + pad;
  }
  *min_v = gmin;
  *max_v = gmax;
  return true;
}

void VtkViewWidget::setClipEnabled(bool on) {
  clip_enabled_ = on;
  updateClipPlane();
  applyClipToLoadedParticles();
}

void VtkViewWidget::setClipAxis(int axis) {
  clip_axis_ = std::max(0, std::min(2, axis));
  updateClipPlane();
  applyClipToLoadedParticles();
}

void VtkViewWidget::setClipOriginFraction(double f) {
  clip_frac_ = std::max(0.0, std::min(1.0, f));
  updateClipPlane();
  applyClipToLoadedParticles();
}

void VtkViewWidget::applyClipToLoadedParticles() {
  for (auto &a : particles_) {
    if (!a.gauss || !a.poly) continue;
    if (!clip_enabled_) {
      a.gauss->SetInputData(a.poly);
    } else {
      auto clip = vtkSmartPointer<vtkClipPolyData>::New();
      clip->SetInputData(a.poly);
      clip->SetClipFunction(clip_plane_);
      clip->InsideOutOff();
      clip->Update();
      auto out = vtkSmartPointer<vtkPolyData>::New();
      out->DeepCopy(clip->GetOutput());
      a.gauss->SetInputData(out);
    }
    a.gauss->SetScaleArray(nullptr);
    a.gauss->SetScaleFactor(particle_radius_);
    applyColoring(a);
    a.gauss->Modified();
  }
  render();
}

void VtkViewWidget::updateClipPlane() {
  double bounds[6] = {0, 1, 0, 1, 0, 1};
  bool any = false;
  auto accumulate = [&](const QVector<NamedActor> &list) {
    for (const auto &a : list) {
      if (!a.poly) continue;
      double b[6];
      a.poly->GetBounds(b);
      if (!any) {
        for (int i = 0; i < 6; ++i) bounds[i] = b[i];
        any = true;
      } else {
        for (int i = 0; i < 3; ++i) {
          bounds[2 * i] = std::min(bounds[2 * i], b[2 * i]);
          bounds[2 * i + 1] = std::max(bounds[2 * i + 1], b[2 * i + 1]);
        }
      }
    }
  };
  accumulate(geometry_);
  accumulate(particles_);
  if (!any) return;
  double n[3] = {0, 0, 0};
  n[clip_axis_] = 1.0;
  const double o = bounds[2 * clip_axis_] + clip_frac_ * (bounds[2 * clip_axis_ + 1] - bounds[2 * clip_axis_]);
  double origin[3] = {(bounds[0] + bounds[1]) * 0.5, (bounds[2] + bounds[3]) * 0.5, (bounds[4] + bounds[5]) * 0.5};
  origin[clip_axis_] = o;
  clip_plane_->SetNormal(n);
  clip_plane_->SetOrigin(origin);
}

void VtkViewWidget::resetCamera() {
  // 2D cases (Zheng etc.) have zero Z thickness; plain ResetCamera can clip everything away.
  double bounds[6];
  renderer_->ComputeVisiblePropBounds(bounds);
  bool valid = true;
  for (double v : bounds) {
    if (!std::isfinite(v)) {
      valid = false;
      break;
    }
  }
  if (valid) {
    double max_ext = 0.0;
    for (int i = 0; i < 3; ++i) max_ext = std::max(max_ext, bounds[2 * i + 1] - bounds[2 * i]);
    if (max_ext < 1e-12) max_ext = 1.0;
    const double pad = 0.08 * max_ext;
    for (int i = 0; i < 3; ++i) {
      if (bounds[2 * i + 1] - bounds[2 * i] < 1e-9) {
        const double mid = 0.5 * (bounds[2 * i] + bounds[2 * i + 1]);
        bounds[2 * i] = mid - pad;
        bounds[2 * i + 1] = mid + pad;
      }
    }
    renderer_->ResetCamera(bounds);
  } else {
    renderer_->ResetCamera();
  }
  render();
}

void VtkViewWidget::render() {
  if (window_) window_->Render();
}

QStringList VtkViewWidget::geometryNames() const {
  QStringList out;
  for (const auto &a : geometry_) out << a.name;
  return out;
}

QStringList VtkViewWidget::particleNames() const {
  QStringList out;
  for (const auto &a : particles_) out << a.name;
  return out;
}

std::pair<double, double> VtkViewWidget::dataRangeForField(const QString &field) const {
  double lo = 0, hi = 1;
  bool any = false;
  for (const auto &a : particles_) {
    if (!a.poly) continue;
    auto *arr = a.poly->GetPointData()->GetArray(field.toUtf8().constData());
    if (!arr) continue;
    double r[2];
    arr->GetRange(r);
    if (!any) {
      lo = r[0];
      hi = r[1];
      any = true;
    } else {
      lo = std::min(lo, r[0]);
      hi = std::max(hi, r[1]);
    }
  }
  return {lo, hi};
}
