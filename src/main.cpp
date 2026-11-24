#include "topology/app/Application.hpp"
#include "topology/medical/MedicalModes.hpp"
#include <iostream>
#include <stdexcept>
#include <cmath>
#include <charconv>

int main(int argc, char **argv) {
  try {
    topology::RunOptions options;
    bool explicitFullCT = false, annotationBox = false, explicitMedicalMode = false;
    for (int i = 1; i < argc; ++i) {
      const std::string argument = argv[i];
      const auto value = [&]() -> std::string {
        if (i + 1 >= argc)
          throw std::invalid_argument("Missing value for " + argument);
        return argv[++i];
      };
      const auto integer = [&] {
        const auto s = value();
        int n = 0;
        const auto end = s.data() + s.size();
        const auto parsed = std::from_chars(s.data(), end, n);
        if (parsed.ec != std::errc{} || parsed.ptr != end)
          throw std::invalid_argument("Expected integer for " + argument);
        return n;
      };
      if (argument == "--basin-view" && options.basin.image.empty()) {
        options.basin.image = value();
        if (options.basin.image.empty()) throw std::invalid_argument("Basin image path cannot be empty");
      } else if (argument == "--basin-sequence" && !options.basin.sequence) {
        const auto sequence = value();
        using Sequence = topology::ResearchSequence;
        if (sequence == "ct") options.basin.sequence = Sequence::Ct;
        else if (sequence == "flair") options.basin.sequence = Sequence::Flair;
        else if (sequence == "mra") options.basin.sequence = Sequence::Mra;
        else throw std::invalid_argument("Expected --basin-sequence ct|flair|mra");
      } else if ((argument == "--basin-box" && !options.basin.roi) ||
                 (argument == "--calibration-box" && !options.basin.calibration)) {
        topology::VolumeBox box;
        for (int a = 0; a < 3; ++a) box.low[a] = integer();
        for (int a = 0; a < 3; ++a) box.high[a] = integer();
        (argument == "--basin-box" ? options.basin.roi : options.basin.calibration) = box;
      } else if (argument == "--channel" && !options.basin.channel) {
        const int n = integer();
        if (n < 0) throw std::invalid_argument("Channel cannot be negative");
        options.basin.channel = static_cast<unsigned>(n);
      } else if (argument == "--zero-background" && !options.basin.zeroBackground)
        options.basin.zeroBackground = true;
      else if (argument == "--smoke-test")
        options.smokeTest = true;
      else if (argument == "--ct")
        options.medical = true;
      else if (argument == "--ct-file") {
        options.medical = true;
        options.ctFile = value();
        if (options.ctFile.empty()) throw std::invalid_argument("--ct-file cannot be empty");
      } else if (argument == "--select-suggestion") {
        options.selectSuggestion = integer();
        if (options.selectSuggestion < 1) throw std::invalid_argument("--select-suggestion counts from 1");
      } else if (argument == "--export-subtree") {
        options.exportSubtree = true;
      } else if (argument == "--analysis-field") {
        options.analysisField = value();
        if (options.analysisField.empty()) throw std::invalid_argument("--analysis-field cannot be empty");
      }
      else if (argument == "--hu-example")
        options.intensityExample = true;
      else if (argument == "--hu-threshold") {
        options.huThreshold = std::stof(value());
        if (!std::isfinite(options.huThreshold) || options.huThreshold < 19 ||
            options.huThreshold > 90)
          throw std::invalid_argument("Expected --hu-threshold 19..90");
      } else if (argument == "--ct-dir")
        options.ctDirectory = value();
      else if (argument == "--ct-case") {
        const auto text = value();
        std::size_t consumed = 0;
        options.ctCase = std::stoi(text, &consumed);
        if (options.ctCase < 0 || consumed != text.size())
          throw std::invalid_argument("--ct-case must be a nonnegative integer");
      }
      else if (argument == "--full-ct")
        explicitFullCT = true;
      else if (argument == "--roi-selected-label") {
        annotationBox = true;
        options.includeRelatedLabels = false;
      }
      else if (argument == "--ct-preview")
        options.ctPreview = true;
      else if (argument == "--ct-analyze")
        options.ctAnalyze = true;
      else if (argument == "--ct-continuous-measures")
        options.ctContinuousMeasures = true;
      else if (argument == "--roi-margin-mm") {
        annotationBox = true;
        options.roiMarginMm = std::stof(value());
        if (!std::isfinite(options.roiMarginMm) || options.roiMarginMm < 0 || options.roiMarginMm > 100)
          throw std::invalid_argument("Expected --roi-margin-mm 0..100");
      }
      else if (argument == "--organ") {
        annotationBox = true;
        options.organ = std::stoi(value());
        if (options.organ < 1 || options.organ > 6)
          throw std::invalid_argument("Expected --organ 1..6");
      } else if (argument == "--select-node") {
        options.selectedNode = std::stoi(value());
        if (options.selectedNode < 0)
          throw std::invalid_argument("Expected a nonnegative node ID");
      } else if (argument == "--field") {
        const auto field = value();
        if (field != "hu" && field != "height" && field != "contrast")
          throw std::invalid_argument("Expected --field hu|height|contrast");
        options.field = field == "contrast" ? 2 : field == "height" ? 1 : 0;
      } else if (argument == "--medical-mode") {
        explicitMedicalMode = true;
        options.medicalMode = topology::parseMedicalMode(value());
      } else if (argument == "--frames") {
        options.frames = std::stoi(value());
        if (options.frames < 1)
          throw std::invalid_argument("--frames must be positive");
      } else if (argument == "--screenshot")
        options.screenshot = value();
      else if (argument == "--shape") {
        const auto shape = value();
        if (shape == "torus")
          options.shape = topology::Shape::VerticalTorus;
        else if (shape == "sphere")
          options.shape = topology::Shape::Sphere;
        else if (shape == "horizontal")
          options.shape = topology::Shape::HorizontalTorus;
        else if (shape == "branched")
          options.shape = topology::Shape::BranchedTorus;
        else if (shape == "twin-peaks")
          options.shape = topology::Shape::TwinPeaks;
        else
          throw std::invalid_argument(
              "Expected --shape torus|sphere|horizontal|branched|twin-peaks");
      } else if (argument == "--mode") {
        const auto mode = value();
        if (mode != "reeb" && mode != "mapper" && mode != "contour")
          throw std::invalid_argument("Expected --mode reeb|mapper|contour");
        options.mapper = mode == "mapper";
        options.contour = mode == "contour";
      } else if (argument == "--help") {
        std::cout
            << "Topology Lab\n  --shape "
               "torus|sphere|horizontal|branched|twin-peaks\n  --mode "
               "reeb|mapper|contour\n"
               "  --ct [--ct-dir directory]   Preview a full CT (native trilinear default)\n"
               "  --ct-file CT.nii.gz         Open a loose CT (e.g. TotalSegmentator; unset units = mm)\n"
               "  --analysis-field FIELD.nii.gz  Denoised field on the CT grid; replaces raw HU\n"
               "  --select-suggestion K       Select the K-th suggested branch (subtree volume)\n"
               "  --export-subtree            Export the selected subtree as NIfTI (+ JSON)\n"
               "  --basin-view IMAGE --basin-sequence ct|flair|mra\n"
               "    --basin-box x0 y0 z0 x1 y1 z1  Native ROI, upper bounds exclusive\n"
               "    MRA: --calibration-box x0 y0 z0 x1 y1 z1\n"
               "    FLAIR: --zero-background [--channel N] (zero-based for 4D)\n"
               "  --hu-example [--hu-threshold 19..90]  Synthetic intensity "
               "lesson\n"
               "  --field hu|height|contrast --medical-mode "
                 "merge|split|contour|trilinear\n"
                "  --select-node N           Select a visible CT graph node\n"
                "  --ct-case N               Load a specific case (auto prefers 8, then first available)\n"
               "  --roi-margin-mm 0..100    Organ box margin for every medical mode (default 20 mm)\n"
               "  --full-ct                 Override legacy annotation-box options\n"
               "  --organ 1..6              Explicitly use an annotation-bounded box (legacy)\n"
               "  --roi-selected-label      Box only the selected label (no LiST liver/tumor union)\n"
               "  --ct-preview              Load trilinear CT without computing topology\n"
               "  --ct-analyze              Start exact trilinear analysis after CT preview\n"
               "  --ct-continuous-measures  Also compute optional continuous branch bounds\n"
               "  --frames N                 Render N frames in a hidden "
               "window\n"
               "  --screenshot output.ppm    Save the last frame (first if "
               "interactive)\n"
               "  --smoke-test               Exercise all surfaces and both "
               "graph modes\n";
        return 0;
      } else
        throw std::invalid_argument("Unknown option: " + argument);
    }
    const auto &basin = options.basin;
    if (!basin.image.empty()) {
      if (options.medical || options.intensityExample || options.smokeTest || options.contour ||
          options.mapper || explicitMedicalMode || annotationBox || explicitFullCT || options.field ||
          options.selectedNode >= 0 || options.ctCase >= 0)
        throw std::invalid_argument("Use basin view separately from CT, surface and HU example modes");
      if (!basin.roi || !basin.sequence)
        throw std::invalid_argument("--basin-view requires --basin-sequence and --basin-box");
    } else if (basin.roi || basin.sequence || basin.calibration || basin.channel || basin.zeroBackground)
      throw std::invalid_argument("Basin options require --basin-view IMAGE");
    if (options.exportSubtree && !options.selectSuggestion && options.selectedNode < 0)
      throw std::invalid_argument("--export-subtree requires --select-suggestion or --select-node");
    if (options.selectSuggestion && options.medicalMode != 5)
      throw std::invalid_argument("--select-suggestion requires the trilinear contour tree");
    if (!options.analysisField.empty() && !options.medical)
      throw std::invalid_argument("--analysis-field requires --ct or --ct-file");
    options.fullCT = explicitFullCT || !annotationBox;
    if (options.field != 0 && !explicitMedicalMode) options.medicalMode = 1;
    if (options.field == 2 && (!options.medical || (options.medicalMode != 1 && options.medicalMode != 2 &&
                                                    options.medicalMode != 4)))
      throw std::invalid_argument("Local contrast requires --ct with merge, split or contour");
    if (options.contour && options.shape != topology::Shape::Sphere &&
        options.shape != topology::Shape::TwinPeaks)
      throw std::invalid_argument(
          "Contour reference requires --shape sphere or twin-peaks");
    if (options.smokeTest && options.medical)
      throw std::invalid_argument(
          "Use --ct --frames N for medical smoke rendering");
    if (options.ctPreview && (options.ctAnalyze || options.ctContinuousMeasures))
      throw std::invalid_argument("--ct-preview cannot request topology or continuous measures");
    if (options.ctPreview && options.selectedNode >= 0)
      throw std::invalid_argument("--ct-preview has no graph to select");
    if ((options.ctPreview || options.ctAnalyze || options.ctContinuousMeasures) &&
        (!options.medical || options.medicalMode != 5))
      throw std::invalid_argument("CT preview/analysis options require --ct --medical-mode trilinear");
    if (options.intensityExample && (options.medical || options.smokeTest))
      throw std::invalid_argument(
          "Use --hu-example separately from --ct and --smoke-test");
    return topology::Application(options).run();
  } catch (const std::exception &error) {
    std::cerr << "Topology Lab: " << error.what() << '\n';
    return 1;
  }
}
