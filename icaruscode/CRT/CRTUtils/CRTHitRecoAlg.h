#ifndef CRTHITRECOALG_H_SEEN
#define CRTHITRECOALG_H_SEEN
////////////////////////////////////////////////////////////////////
// CRTHitRecoAlg.h
//
// Functions for CRT hit reconstruction
// Chris Hilgenberg (Chris.Hilgenberg@colostate.edu), June 2020
////////////////////////////////////////////////////////////////////

// framework
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"
#include "canvas/Persistency/Common/FindManyP.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "canvas/Persistency/Common/PtrVector.h"
#include "fhiclcpp/ParameterSet.h"
#include "larcorealg/CoreUtils/NumericUtils.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

// LArSoft
#include "larcore/Geometry/AuxDetGeometry.h"
#include "larcore/Geometry/Geometry.h"
#include "larcorealg/Geometry/GeometryCore.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/Track.h"
#include "lardataobj/Simulation/AuxDetSimChannel.h"

// Utility libraries
#include "cetlib/pow.h"  // cet::sum_of_squares()
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Table.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

// icaruscode includes
#include "icaruscode/CRT/CRTUtils/CRTCommonUtils.h"
#include "icaruscode/CRT/CRTUtils/TopCRTTimingTables.h"
#include "sbnobj/Common/CRT/CRTHit.hh"
#include "sbnobj/ICARUS/CRT/CRTData.hh"

#include "icaruscode/Decode/ChannelMapping/IICARUSChannelMap.h"
// c++
#include <stdio.h>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <utility>
#include <vector>
// ROOT
#include "TGeoManager.h"
#include "TVector3.h"

using std::map;
using std::pair;
using std::string;
using std::vector;

namespace icarus::crt {
class CRTHitRecoAlg;
inline bool sortbytime(const pair<int, ULong64_t>& a,
                       const pair<int, ULong64_t>& b) {
  return (a.second < b.second);
}
}  // namespace icarus::crt

class icarus::crt::CRTHitRecoAlg {
 public:
  using CRTData = icarus::crt::CRTData;
  using CRTHit = sbn::crt::CRTHit;
  
  explicit CRTHitRecoAlg(const fhicl::ParameterSet& pset);
  CRTHitRecoAlg();
  void reconfigure(const fhicl::ParameterSet& pset);

  // produce CRTHits with associated data indices from input vector of CRTData
  vector<pair<CRTHit, vector<int>>> CreateCRTHits(
      vector<art::Ptr<CRTData>> crtList, uint64_t trigger_timestamp);

  // preselection based on charge in a CRTData
  vector<art::Ptr<CRTData>> PreselectCRTData(
      const vector<art::Ptr<CRTData>>& crtList, uint64_t trigger_timestamp);

  // Function to make filling a CRTHit a bit faster
  CRTHit FillCRTHit(vector<uint8_t> tfeb_id,
                    map<uint8_t, vector<pair<int, float>>> tpesmap,
                    float peshit, uint64_t time0, Long64_t time1, int plane,
                    double x, double ex, double y, double ey, double z,
                    double ez, string tagger);
  
  /// Returns whether the algorithm is configured to process data (vs. simulation).
  bool isData() const { return fData; }

 private:
  geo::AuxDetGeometryCore const* fAuxDetGeom;

  CRTCommonUtils fCrtutils;

  // Params from fcl file
  bool fVerbose;           ///< print info
  bool foutCSVFile;        ///< FCL input: Write a CSV File?
  std::string fCSVFile;    ///< FCL input: file name for output CSV File
  bool fUseReadoutWindow;  ///< Only reconstruct hits within TPC readout window
  double fQPed;            ///< Pedestal offset of SiPMs [ADC]
  double fQSlope;          ///< Pedestal slope of SiPMs [ADC/photon]
  double fPropDelay;       ///< propegation time [ns/cm]
  double fPEThresh;  ///< threshold[PE] above which charge amplitudes used in
                     ///< hit reco
  double ftopGain;   ///< Dummy Top CRT Gain Value
  double ftopPed;    ///< Dummy Top CRT Pedestal Value
  uint64_t fSiPMtoFEBdelay;  ///< SiPM to FEB cable induced delay: 11.6 [ns]
  uint64_t fCoinWindow;      ///< Coincidence window used for grouping side CRT
                             ///< triggers [ns]
  uint64_t fCrtWindow;  ///< Looking data window within trigger timestamp [ns]
  std::ofstream filecsv;
  bool fData;  ///< look for only data
  double fGlobalT0Offset;  ///< Offset to be applied to MC CRT hit times.
  double fDataTimeOffset;  ///< [ns] added to all data CRT hit times (CRT-PMT alignment)
  bool fSideFebTimeOffsets;  ///< add the Side FEB `timeoffset` of the CRT timing database (data)
  // See DocDB 34763 for CRT Time distributions before and after this 
  // fGlobalT0Offset parameter was moved to the  CRTHitRecoAlg.

  const icarusDB::IICARUSChannelMap* fChannelMap = nullptr;

  /// Top CRT residual time calibration on top of the sector mask (`TopCRTTimeCalibration`):
  /// walk vs faintest channel PE and FEB offsets (CRT timing database) on data; walk only on simulation.
  struct TopCRTTimeCalib {
    bool enabled = false;
    bool applyToSim = false;             ///< apply walk + global shift also to simulation
    std::vector<double> timeWalkFaintestChannelEdges; ///< bin edges in ln(faintest channel PE)
    std::vector<double> walkCorr;        ///< walk correction per bin [ns]
    std::map<int, double> chanOffset;    ///< mac5 * 32 + channel -> offset [ns]
    double globalShift = 0.;             ///< subtracted to keep the absolute scale [ns]
  } fTopTimeCalib;

  /// Reads the `TopCRTTimeCalibration` table (if present).
  void ConfigureTopTimeCalib(fhicl::ParameterSet const& pset);

  /// South wall time correction (`SouthTimeCorrection`): per-FEB delay from the distance of the hit
  /// to the readout end of the strip (+ module offset), instead of the average delay.
  struct SouthTimeCorr {
    bool enabled = false;
    double propDelay = 0.;               ///< effective propagation delay [ns/cm]
    std::set<int> febsWithSwappedReadout;  ///< FEBs (mac5) with the SiPMs at the strip end opposite to the GDML default
    std::map<int, double> moduleOffset;  ///< GDML module number -> offset [ns]
  } fSouthTimeCorr;

  /// Reads the `SouthTimeCorrection` table (if present).
  void ConfigureSouthTimeCorr(fhicl::ParameterSet const& pset);

  /// Delay [ns] of a South FEB: SiPMtoFEBdelay + propDelay * distance from the readout + module offset.
  double SouthFebDelay(int mac, int chan, geo::Point_t const& hitPoint);

  /// Shifts all the time stamps of a hit by `dt` [ns].
  static void ShiftHitTime(sbn::crt::CRTHit& hit, double dt);

  /// GDML module number (`volAuxDetMINOSmodule<N>...`) of an AuxDet, -1 if none.
  int ModuleNumber(std::size_t adid) const;

  /// Correction [ns] added to the Top CRT hit time; `pe`: PE of the 32 channels, `maxx`/`maxz`: hit strips.
  double TopTimeCalibCorrection(int mac, float const pe[32], int maxx,
                                int maxz) const;

  // Given top CRTData product, produce CRTHit
  CRTHit MakeTopHit(art::Ptr<CRTData> data, ULong64_t GlobalTrigger[]);
  // Given bottom CRTData product, produce CRTHit
  CRTHit MakeBottomHit(art::Ptr<CRTData> data);
  // Given vector of side CRTData products, produce CRTHit
  CRTHit MakeSideHit(vector<art::Ptr<CRTData>> coinData,
                     ULong64_t GlobalTrigger[]);
  // Check if a hit is empty
  bool IsEmptyHit(CRTHit hit);
  // function to appply appropriate prop delay for Side full vs cut modules
  // (North and South walls are cut modules)
  int64_t RegionDelay(std::string const& region) const;

  /// Side CRT hits referred to the Side Global Trigger from the Side T1 resets (`SideGlobalTrigger`, N. Vardy)
  /// instead of the Top CRT one.
  bool fSideGlobalTrigger = false;
  /// T1 reset delay [ns] of a FEB (simulation mac5) from the CRT timing database; throws if missing.
  long ResetDelay(int mac) const;
  /// Reads the `SideGlobalTrigger` table (if present).
  void ConfigureSideGlobalTrigger(fhicl::ParameterSet const& pset);
  /// Side GT group: West walls and North (true), East walls and South (false).
  static bool IsSideGTWest(std::string const& region) {
    return region == "WestSouth" || region == "WestCenter" || region == "WestNorth" || region == "North";
  }
  // Top CRT sector timing correction (DocDB 29405): moved to TopCRTTimingTables.h, shared with the simulation.
  static bool compareBytime(art::Ptr<CRTData> const& a,
                            art::Ptr<CRTData> const& b) {
    return a->fTs0 < b->fTs0;
  }
};  // class CRTHitRecoAlg

namespace icarus::crt {
ULong64_t GetMode(std::vector<std::pair<int, ULong64_t>> vector);

}  // namespace icarus::crt



#endif
