#include "sha256.hpp"

#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <IGESControl_Controller.hxx>
#include <IGESControl_Reader.hxx>
#include <IGESControl_Writer.hxx>
#include <Interface_Static.hxx>
#include <Poly_Triangulation.hxx>
#include <STEPControl_Reader.hxx>
#include <STEPControl_Writer.hxx>
#include <Standard_Failure.hxx>
#include <Standard_Version.hxx>
#include <StlAPI_Writer.hxx>
#include <TopAbs.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Trsf.hxx>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr const char *kToolVersion = "0.1.0";
constexpr double kSewTolMm = 0.01;

struct Options {
  std::string input;
  std::string output;
  std::string report;
  std::string output_unit = "mm";  // match existing client-CAD STL path (mm → m in VTK)
  double linear_deflection_m = 1.0e-4;  // 0.1 mm default preview start
  double angular_deflection_rad = 0.2;
  std::string mode = "volume";  // volume | preview
  bool version_only = false;
  std::string write_sample_dir;
};

struct ImportError : std::runtime_error {
  std::string code;
  std::string stage;
  ImportError(std::string c, std::string s, const std::string &msg)
      : std::runtime_error(msg), code(std::move(c)), stage(std::move(s)) {}
};

std::string lower_ext(const fs::path &p) {
  std::string e = p.extension().string();
  std::transform(e.begin(), e.end(), e.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return e;
}

std::string json_escape(const std::string &s) {
  std::string o;
  o.reserve(s.size() + 8);
  for (char c : s) {
    switch (c) {
      case '"':
        o += "\\\"";
        break;
      case '\\':
        o += "\\\\";
        break;
      case '\n':
        o += "\\n";
        break;
      case '\r':
        o += "\\r";
        break;
      case '\t':
        o += "\\t";
        break;
      default:
        o += c;
        break;
    }
  }
  return o;
}

bool looks_like_json_number(const std::string &v) {
  if (v.empty()) return false;
  size_t i = 0;
  if (v[i] == '-' || v[i] == '+') ++i;
  bool any_digit = false;
  bool saw_dot = false;
  bool saw_exp = false;
  for (; i < v.size(); ++i) {
    const unsigned char c = static_cast<unsigned char>(v[i]);
    if (std::isdigit(c)) {
      any_digit = true;
      continue;
    }
    if (c == '.' && !saw_dot && !saw_exp) {
      saw_dot = true;
      continue;
    }
    if ((c == 'e' || c == 'E') && any_digit && !saw_exp) {
      saw_exp = true;
      if (i + 1 < v.size() && (v[i + 1] == '+' || v[i + 1] == '-')) ++i;
      continue;
    }
    return false;
  }
  return any_digit;
}

void write_report(const std::string &path, const std::map<std::string, std::string> &fields) {
  if (path.empty()) return;
  if (auto parent = fs::path(path).parent_path(); !parent.empty()) fs::create_directories(parent);
  std::ostringstream ss;
  ss << "{\n";
  bool first = true;
  for (const auto &kv : fields) {
    if (!first) ss << ",\n";
    first = false;
    const std::string &v = kv.second;
    const bool raw = v == "true" || v == "false" || v == "null" ||
                     (!v.empty() && (v[0] == '{' || v[0] == '[')) || looks_like_json_number(v);
    ss << "  \"" << json_escape(kv.first) << "\": ";
    if (raw)
      ss << v;
    else
      ss << "\"" << json_escape(v) << "\"";
  }
  ss << "\n}\n";
  std::ofstream out(path);
  if (!out) throw ImportError("IO_REPORT", "report", "cannot write report: " + path);
  out << ss.str();
}

Options parse_args(int argc, char **argv) {
  Options o;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto need = [&](const char *name) -> std::string {
      if (i + 1 >= argc) throw ImportError("ARG", "cli", std::string("missing value for ") + name);
      return argv[++i];
    };
    if (a == "--version") {
      o.version_only = true;
    } else if (a == "--input") {
      o.input = need("--input");
    } else if (a == "--output") {
      o.output = need("--output");
    } else if (a == "--report") {
      o.report = need("--report");
    } else if (a == "--output-unit") {
      o.output_unit = need("--output-unit");
    } else if (a == "--linear-deflection-m") {
      o.linear_deflection_m = std::stod(need("--linear-deflection-m"));
    } else if (a == "--angular-deflection-rad") {
      o.angular_deflection_rad = std::stod(need("--angular-deflection-rad"));
    } else if (a == "--mode") {
      o.mode = need("--mode");
    } else if (a == "--write-sample") {
      o.write_sample_dir = need("--write-sample");
    } else if (a == "--help" || a == "-h") {
      std::cout
          << "ophelie-cad-import " << kToolVersion << "\n"
          << "  --input <file.step|.stp|.iges|.igs>\n"
          << "  --output <out.stl>\n"
          << "  --report <report.json>\n"
          << "  --output-unit <mm|m>          (default mm; matches client-CAD STL path)\n"
          << "  --linear-deflection-m <v>    (default 1e-4)\n"
          << "  --angular-deflection-rad <v> (default 0.2)\n"
          << "  --mode <volume|preview>      (default volume)\n"
          << "  --write-sample <dir>         write box.step / box.iges for smoke tests\n"
          << "  --version\n";
      std::exit(0);
    } else {
      throw ImportError("ARG", "cli", "unknown argument: " + a);
    }
  }
  return o;
}

void configure_occt_units_mm() {
  // Work in millimetres so output STL matches existing client-CAD import (mm → m in VTK).
  Interface_Static::SetCVal("xstep.cascade.unit", "MM");
  Interface_Static::SetCVal("write.step.unit", "MM");
  Interface_Static::SetIVal("read.step.product.mode", 1);
  Interface_Static::SetIVal("read.iges.bspline.approxd1.mode", 0);
}

std::string detect_format(const fs::path &p) {
  const std::string e = lower_ext(p);
  if (e == ".step" || e == ".stp") return "step";
  if (e == ".iges" || e == ".igs") return "iges";
  if (e == ".igns") {
    throw ImportError("FMT_IGNS", "detect",
                      ".igns is not a standard IGES extension; provide .iges/.igs or confirm content first");
  }
  throw ImportError("FMT", "detect", "unsupported extension: " + e);
}

TopoDS_Shape read_step(const std::string &path, std::map<std::string, std::string> &rep) {
  STEPControl_Reader reader;
  const IFSelect_ReturnStatus st = reader.ReadFile(path.c_str());
  if (st != IFSelect_RetDone) {
    throw ImportError("STEP_READ", "read", "STEP ReadFile failed (status=" + std::to_string(int(st)) + ")");
  }
  const Standard_Integer nroots = reader.NbRootsForTransfer();
  rep["transfer_roots"] = std::to_string(int(nroots));
  if (nroots <= 0) throw ImportError("STEP_EMPTY", "transfer", "STEP has no transferable roots");
  const Standard_Integer ntrans = reader.TransferRoots();
  rep["transfer_count"] = std::to_string(int(ntrans));
  if (ntrans <= 0) throw ImportError("STEP_TRANSFER", "transfer", "STEP TransferRoots transferred nothing");
  TopoDS_Shape shape = reader.OneShape();
  if (shape.IsNull()) throw ImportError("STEP_NULL", "transfer", "STEP produced null shape");
  return shape;
}

TopoDS_Shape read_iges(const std::string &path, std::map<std::string, std::string> &rep) {
  IGESControl_Controller::Init();
  IGESControl_Reader reader;
  const IFSelect_ReturnStatus st = reader.ReadFile(path.c_str());
  if (st != IFSelect_RetDone) {
    throw ImportError("IGES_READ", "read", "IGES ReadFile failed (status=" + std::to_string(int(st)) + ")");
  }
  const Standard_Integer nroots = reader.NbRootsForTransfer();
  rep["transfer_roots"] = std::to_string(int(nroots));
  if (nroots <= 0) throw ImportError("IGES_EMPTY", "transfer", "IGES has no transferable roots");
  const Standard_Integer ntrans = reader.TransferRoots();
  rep["transfer_count"] = std::to_string(int(ntrans));
  if (ntrans <= 0) throw ImportError("IGES_TRANSFER", "transfer", "IGES TransferRoots transferred nothing");
  TopoDS_Shape shape = reader.OneShape();
  if (shape.IsNull()) throw ImportError("IGES_NULL", "transfer", "IGES produced null shape");
  return shape;
}

struct ShapeStats {
  int solids = 0;
  int shells = 0;
  int faces = 0;
  int compounds = 0;
};

ShapeStats count_topology(const TopoDS_Shape &s) {
  ShapeStats st;
  for (TopExp_Explorer ex(s, TopAbs_SOLID); ex.More(); ex.Next()) ++st.solids;
  for (TopExp_Explorer ex(s, TopAbs_SHELL); ex.More(); ex.Next()) ++st.shells;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) ++st.faces;
  for (TopExp_Explorer ex(s, TopAbs_COMPOUND); ex.More(); ex.Next()) ++st.compounds;
  return st;
}

TopoDS_Shape try_make_solid_from_shells(const TopoDS_Shape &in, std::map<std::string, std::string> &rep) {
  ShapeStats st = count_topology(in);
  if (st.solids > 0) return in;

  BRepBuilderAPI_MakeSolid maker;
  int shells_added = 0;
  for (TopExp_Explorer ex(in, TopAbs_SHELL); ex.More(); ex.Next()) {
    maker.Add(TopoDS::Shell(ex.Current()));
    ++shells_added;
  }
  rep["solid_from_shell_count"] = std::to_string(shells_added);
  if (shells_added == 0) return in;
  if (!maker.IsDone()) {
    rep["solid_from_shell"] = "false";
    return in;
  }
  TopoDS_Solid solid = maker.Solid();
  if (solid.IsNull()) {
    rep["solid_from_shell"] = "false";
    return in;
  }
  rep["solid_from_shell"] = "true";
  return solid;
}

TopoDS_Shape maybe_sew(const TopoDS_Shape &in, const std::string &fmt, std::map<std::string, std::string> &rep) {
  const ShapeStats before = count_topology(in);
  rep["solids_before"] = std::to_string(before.solids);
  rep["shells_before"] = std::to_string(before.shells);
  rep["faces_before"] = std::to_string(before.faces);

  // Sewing only when IGES (or STEP) arrives as open shells/faces without solids.
  const bool need_sew = (before.solids == 0 && before.faces > 0);
  rep["sewing_applied"] = need_sew ? "true" : "false";
  rep["sewing_tol_mm"] = std::to_string(kSewTolMm);
  TopoDS_Shape shape = in;
  if (need_sew) {
    BRepBuilderAPI_Sewing sewer(kSewTolMm);
    sewer.Add(in);
    sewer.Perform();
    shape = sewer.SewedShape();
    if (shape.IsNull()) {
      throw ImportError("SEW_NULL", "sewing", "sewing produced null shape");
    }
    const ShapeStats after = count_topology(shape);
    rep["solids_after_sew"] = std::to_string(after.solids);
    rep["shells_after_sew"] = std::to_string(after.shells);
    rep["faces_after_sew"] = std::to_string(after.faces);
  }

  shape = try_make_solid_from_shells(shape, rep);
  (void)fmt;
  return shape;
}

void analyze_bbox_volume(const TopoDS_Shape &s, std::map<std::string, std::string> &rep, double scale_to_mm) {
  Bnd_Box box;
  BRepBndLib::Add(s, box);
  if (box.IsVoid()) throw ImportError("BBOX_VOID", "check", "shape bounding box is void");
  Standard_Real xmin, ymin, zmin, xmax, ymax, zmax;
  box.Get(xmin, ymin, zmin, xmax, ymax, zmax);
  // OCCT work coords treated as mm after unit config; scale_to_mm is usually 1.
  auto mm = [scale_to_mm](double v) { return v * scale_to_mm; };
  rep["bbox_min_mm"] = "[" + std::to_string(mm(xmin)) + "," + std::to_string(mm(ymin)) + "," +
                       std::to_string(mm(zmin)) + "]";
  rep["bbox_max_mm"] = "[" + std::to_string(mm(xmax)) + "," + std::to_string(mm(ymax)) + "," +
                       std::to_string(mm(zmax)) + "]";

  GProp_GProps props;
  BRepGProp::VolumeProperties(s, props);
  const double vol = props.Mass() * std::pow(scale_to_mm, 3.0);
  rep["volume_mm3"] = std::to_string(vol);
  rep["volume_closed_positive"] = (vol > 1e-6) ? "true" : "false";
}

bool shape_is_valid(const TopoDS_Shape &s) {
  BRepCheck_Analyzer ana(s, Standard_True);
  return ana.IsValid() == Standard_True;
}

int count_triangles(const TopoDS_Shape &s) {
  int n = 0;
  for (TopExp_Explorer ex(s, TopAbs_FACE); ex.More(); ex.Next()) {
    TopLoc_Location loc;
    Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(TopoDS::Face(ex.Current()), loc);
    if (!tri.IsNull()) n += tri->NbTriangles();
  }
  return n;
}

void mesh_and_write_stl(TopoDS_Shape shape, const Options &opt, std::map<std::string, std::string> &rep) {
  // linear deflection is given in metres; OCCT work unit is mm.
  double lin_mm = opt.linear_deflection_m * 1000.0;
  if (lin_mm <= 0) throw ImportError("MESH_PARAM", "mesh", "linear deflection must be > 0");
  if (opt.output_unit == "m") {
    // Scale shape mm → m so STL coordinates are metres.
    gp_Trsf tr;
    tr.SetScaleFactor(0.001);
    shape.Move(TopLoc_Location(tr));
    lin_mm = opt.linear_deflection_m;  // already in metres of shape coords
    rep["shape_scale_applied"] = "0.001";
  } else if (opt.output_unit == "mm") {
    rep["shape_scale_applied"] = "1";
  } else {
    throw ImportError("UNIT", "cli", "unsupported --output-unit (use mm or m)");
  }

  BRepMesh_IncrementalMesh mesher(shape, lin_mm, Standard_False, opt.angular_deflection_rad, Standard_True);
  mesher.Perform();
  if (!mesher.IsDone()) throw ImportError("MESH_FAIL", "mesh", "BRepMesh_IncrementalMesh failed");

  const int ntri = count_triangles(shape);
  rep["triangle_count"] = std::to_string(ntri);
  if (ntri <= 0) throw ImportError("MESH_EMPTY", "mesh", "triangulation produced 0 triangles");

  if (auto parent = fs::path(opt.output).parent_path(); !parent.empty()) fs::create_directories(parent);
  StlAPI_Writer writer;
  writer.ASCIIMode() = Standard_False;
  if (!writer.Write(shape, opt.output.c_str())) {
    throw ImportError("STL_WRITE", "write", "StlAPI_Writer failed for " + opt.output);
  }
  if (!fs::exists(opt.output) || fs::file_size(opt.output) == 0) {
    throw ImportError("STL_EMPTY", "write", "STL missing or empty after write");
  }
}

void write_samples(const std::string &dir) {
  fs::create_directories(dir);
  configure_occt_units_mm();
  // 100 mm cube at origin — known size for C02-style checks.
  TopoDS_Shape box = BRepPrimAPI_MakeBox(100.0, 100.0, 100.0).Shape();

  {
    STEPControl_Writer w;
    if (w.Transfer(box, STEPControl_AsIs) != IFSelect_RetDone)
      throw ImportError("SAMPLE_STEP", "sample", "STEP transfer failed");
    const std::string out = (fs::path(dir) / "box_100mm.step").string();
    if (w.Write(out.c_str()) != IFSelect_RetDone)
      throw ImportError("SAMPLE_STEP", "sample", "STEP write failed");
    std::cout << "wrote " << out << "\n";
  }
  {
    IGESControl_Controller::Init();
    IGESControl_Writer w;
    w.AddShape(box);
    w.ComputeModel();
    const std::string out = (fs::path(dir) / "box_100mm.iges").string();
    if (!w.Write(out.c_str())) throw ImportError("SAMPLE_IGES", "sample", "IGES write failed");
    std::cout << "wrote " << out << "\n";
  }
}

int run_import(const Options &opt) {
  std::map<std::string, std::string> rep;
  rep["tool"] = "ophelie-cad-import";
  rep["tool_version"] = kToolVersion;
  rep["occt_version"] = OCC_VERSION_COMPLETE;
  rep["mode"] = opt.mode;
  rep["output_unit"] = opt.output_unit;
  rep["linear_deflection_m"] = std::to_string(opt.linear_deflection_m);
  rep["angular_deflection_rad"] = std::to_string(opt.angular_deflection_rad);
  rep["work_unit"] = "mm";
  rep["input_path"] = opt.input;
  rep["output_path"] = opt.output;
  rep["ok"] = "false";

  try {
    if (opt.input.empty() || opt.output.empty()) {
      throw ImportError("ARG", "cli", "--input and --output are required");
    }
    if (opt.mode != "volume" && opt.mode != "preview") {
      throw ImportError("ARG", "cli", "--mode must be volume or preview");
    }
    if (!fs::exists(opt.input)) throw ImportError("IO_INPUT", "read", "input not found: " + opt.input);

    rep["input_sha256"] = sha256_file_hex(opt.input);
    const std::string fmt = detect_format(opt.input);
    rep["format"] = fmt;

    configure_occt_units_mm();

    TopoDS_Shape shape = (fmt == "step") ? read_step(opt.input, rep) : read_iges(opt.input, rep);
    // Keep CAD instance locations; do not recenter or swap axes.
    shape.Location(shape.Location());  // no-op clarity: preserve location

    shape = maybe_sew(shape, fmt, rep);
    const ShapeStats topo = count_topology(shape);
    rep["solids"] = std::to_string(topo.solids);
    rep["shells"] = std::to_string(topo.shells);
    rep["faces"] = std::to_string(topo.faces);

    if (topo.faces <= 0) throw ImportError("NO_FACES", "check", "shape has no faces");

    // Multi-solid: report and allow only if a single compound of solids for same role.
    if (topo.solids > 1) {
      rep["multi_solid_warning"] =
          "input contains multiple solids; ensure they belong to the same role and are disjoint";
    }

    const bool valid = shape_is_valid(shape);
    rep["brep_valid"] = valid ? "true" : "false";
    analyze_bbox_volume(shape, rep, 1.0);

    // IGES often arrives with inverted orientation → negative volume; reverse once.
    if (topo.solids > 0 && rep["volume_closed_positive"] == "false") {
      const double vol0 = std::atof(rep["volume_mm3"].c_str());
      if (vol0 < -1.0e-6) {
        shape.Reverse();
        rep["orientation_reversed"] = "true";
        analyze_bbox_volume(shape, rep, 1.0);
      }
    }

    ShapeStats topo2 = count_topology(shape);
    rep["solids"] = std::to_string(topo2.solids);
    rep["shells"] = std::to_string(topo2.shells);
    rep["faces"] = std::to_string(topo2.faces);

    const bool closed_ok = (topo2.solids > 0) && (rep["volume_closed_positive"] == "true");
    rep["volume_check_passed"] = closed_ok ? "true" : "false";

    if (opt.mode == "volume" && !closed_ok) {
      throw ImportError(
          "VOLUME_OPEN", "check",
          "not a closed solid with positive volume (common for IGES surface/shell exports); "
          "desktop will retry --mode preview for display STL, or repair CAD to a watertight solid");
    }
    if (opt.mode == "volume" && !valid) {
      // Soft warn: some valid-looking solids fail analyzer; still require positive volume.
      rep["brep_valid_warning"] = "BRepCheck_Analyzer reported issues; proceeding because volume check passed";
    }

    mesh_and_write_stl(shape, opt, rep);
    rep["output_sha256"] = sha256_file_hex(opt.output);
    rep["ok"] = "true";
    write_report(opt.report, rep);
    std::cout << "ok triangles=" << rep["triangle_count"] << " out=" << opt.output << "\n";
    return 0;
  } catch (const ImportError &e) {
    rep["ok"] = "false";
    rep["error_code"] = e.code;
    rep["error_stage"] = e.stage;
    rep["error_message"] = e.what();
    try {
      write_report(opt.report, rep);
    } catch (...) {
    }
    std::cerr << "error [" << e.code << "/" << e.stage << "] " << e.what() << "\n";
    return 1;
  } catch (const Standard_Failure &e) {
    rep["ok"] = "false";
    rep["error_code"] = "OCCT";
    rep["error_stage"] = "native";
    rep["error_message"] = e.GetMessageString();
    try {
      write_report(opt.report, rep);
    } catch (...) {
    }
    std::cerr << "error [OCCT] " << e.GetMessageString() << "\n";
    return 2;
  } catch (const std::exception &e) {
    rep["ok"] = "false";
    rep["error_code"] = "STD";
    rep["error_stage"] = "unknown";
    rep["error_message"] = e.what();
    try {
      write_report(opt.report, rep);
    } catch (...) {
    }
    std::cerr << "error [STD] " << e.what() << "\n";
    return 3;
  }
}

}  // namespace

int main(int argc, char **argv) {
  try {
    Options opt = parse_args(argc, argv);
    if (opt.version_only) {
      std::cout << "ophelie-cad-import " << kToolVersion << " (OCCT " << OCC_VERSION_COMPLETE << ")\n";
      return 0;
    }
    if (!opt.write_sample_dir.empty()) {
      write_samples(opt.write_sample_dir);
      return 0;
    }
    return run_import(opt);
  } catch (const ImportError &e) {
    std::cerr << "error [" << e.code << "/" << e.stage << "] " << e.what() << "\n";
    return 1;
  } catch (const std::exception &e) {
    std::cerr << "error [STD] " << e.what() << "\n";
    return 3;
  }
}
