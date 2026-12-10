// For some fucked up reason, CLING doesn't like this header, 
// so we'll only include it if we are compiling this test, and hide it if running as a macro.
#if !defined(__CLING__)
#include "pueo/Conventions.h"
#else
R__LOAD_LIBRARY(libpueoEvent);
#endif
#include "TF1.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TTree.h"
#include "AntarcticaGeometry.h"           // AntarcticaRoot
#include "pueo/EventSummary.h"            // pueoAnalysisFramework
#include "pueo/ProbabilityMap.h"          // UCorrelator
#include "pueo/PointingResolutionModel.h"


namespace // Just some globals cuz I am lazy and don't wanna pass a bunch of shit around
{
const auto WHICH_POL  = pueo::pol::kVertical; // Build probability distribution based on the VPol skymap.
const int  WHICH_PEAK = 0 % 3; // Center the probability distribution around this peak of the skymap.
}

namespace{  // forward declarations of unimportant functions, implemented later
pueo::EventSummary retrieve_one_event_summary(int run, int event_number);
pueo::UCorrelator::ProbabilityMap::Params specify_probability_map_settings();
}


void testMap() // This is the meat of this script; it makes 2 probability maps and combines them
{
  TFile debug_file("debug_data.root","RECREATE"); 
  pueo::UCorrelator::ProbabilityMap::Params settings = specify_probability_map_settings();
  // @todo: probably doesn't matter, but I should maybe check if two separate maps sharing the same setting
  // this way would cause any issue.
  pueo::UCorrelator::ProbabilityMap LDB_probability_map(&settings); 
  pueo::UCorrelator::ProbabilityMap TD_probability_map(&settings); 

  // A known LDB event: run 784, event 115752
  pueo::EventSummary myLDBSummary = retrieve_one_event_summary(784, 115752);
  // Why do we need a separate payload_attitude object if the info is already in the EventSummary?
  // IDK but this design is annoying af lol
  pueo::nav::Attitude LDB_payload_attitude = myLDBSummary.location.att();

  // Use the info in the summary of this event (eg skymap peak location, snr, etc)
  // to build the probability map
  LDB_probability_map.add(&myLDBSummary, &LDB_payload_attitude, WHICH_POL, WHICH_PEAK, 1, &debug_file);

  // Next, test the function that combines two maps.
  // First, use a known Taylor Dome event to make another map
  pueo::EventSummary myTDSummary = retrieve_one_event_summary(802, 197894);
  pueo::nav::Attitude TD_payload_attitude = myTDSummary.location.att();
  TD_probability_map.add(&myTDSummary, &TD_payload_attitude, WHICH_POL, WHICH_PEAK, 1, &debug_file);

  LDB_probability_map.combineWith(TD_probability_map);

  TCanvas c1("","", 1000, 1000);
  bool normalized=true;
  LDB_probability_map.segmentationScheme()->Draw("mapcolz", LDB_probability_map.getProbSums(normalized)); 
  c1.SaveAs("TD_and_LDB_testmap.png");

  debug_file.cd(); 
  LDB_probability_map.Write("map"); 
}


namespace
{
pueo::EventSummary retrieve_one_event_summary(int run, int event_number)
{
  // Nothing fancy here
  TFile myFile(Form("/work/rootified/eventSummaries/%d.root", run));
  TTree * myTree = myFile.Get<TTree>("eventTree");
  pueo::EventSummary * mySummary = nullptr;

  // Maybe we should just build the damn index when we make these summary files
  myTree->BuildIndex("eventNumber");
  myTree->SetBranchAddress("eventSummary", &mySummary);
  myTree->GetEntryWithIndex(event_number); 

  // Making a stupid copy: not necessary but makes memory management easy :)
  pueo::EventSummary mySummaryCopy = *mySummary;

  // Manually adjust theta to be positive. This code is obviously very fagile lol.
  if (mySummaryCopy.peak[WHICH_POL][WHICH_PEAK].theta < 0) mySummaryCopy.peak[WHICH_POL][WHICH_PEAK].theta *= -1;
  printf("Source from payload's perspective (down is positive theta): (phi, theta) = (%g, %g)\n",
    mySummaryCopy.peak[WHICH_POL][WHICH_PEAK].phi, mySummaryCopy.peak[WHICH_POL][WHICH_PEAK].theta);

  return mySummaryCopy;
}


pueo::UCorrelator::ProbabilityMap::Params specify_probability_map_settings()
{
  pueo::UCorrelator::ProbabilityMap::Params probability_map_settings;
  probability_map_settings.collision_detection = false;
  probability_map_settings.backwards_params.enhance_threshold = 1e-2;
  probability_map_settings.backwards_params.num_samples_per_bin = 16;
  probability_map_settings.verbosity = 4;

  // The static keyword makes objects live forever.
  // Needed because the probability map class is designed to hold pointers to these external objects,
  // and these objects get destroyed without the static keyword upon function termination.
  // Alternatively we can have these objects in the global scope and drop the static keyword.
  static Refraction::SphRay ref;
  probability_map_settings.refract = &ref;

  // continent binning (ie "segmentation")
  int num_x_bins = 1024, num_y_bins = 1024;
  static StereographicGrid antarctica_map_grid(num_x_bins, num_y_bins);
  probability_map_settings.seg = &antarctica_map_grid;

  // Pointing resolution is a function of SNR, these two functions are just examples.
  int _snr_min = 1, _snr_max = 50;
  TF1 dtheta_vs_snr("ftheta", "[0] / x^[1]", _snr_min, _snr_max); // f(x) = A / x^B
  TF1 dphi_vs_snr  ("fphi",   "[0] / x^[1]", _snr_min, _snr_max);
  dtheta_vs_snr.SetParameter(0, 0.3936); // set parameter A
  dtheta_vs_snr.SetParameter(1, 0.2102); // set parameter B
  dphi_vs_snr.SetParameter(0, 1.065);
  dphi_vs_snr.SetParameter(1, 0.2479);
  static pueo::UCorrelator::PointingResolutionParSNRModel m1(dtheta_vs_snr, dphi_vs_snr, true, true);
  static pueo::UCorrelator::PointingResolutionModelPlusHeadingError m(20, &m1); 
  probability_map_settings.point = &m; 

  return probability_map_settings;
}
}


int main() // main function needed in case we want to compile the macro
{
  testMap();
  return 0;
}
