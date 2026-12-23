#ifndef IC_CRTDETSIMALG_H
#define IC_CRTDETSIMALG_H

//art includes
#include "art/Framework/Principal/Handle.h"
#include "fhiclcpp/ParameterSet.h"
#include "nurandom/RandomUtils/NuRandomService.h"

//larsoft includes
#include "lardataalg/DetectorInfo/DetectorClocksData.h"
#include "lardataalg/DetectorInfo/ElecClock.h"
#include "lardataobj/Simulation/AuxDetSimChannel.h"
#include "larcore/Geometry/Geometry.h"
#include "larcorealg/Geometry/AuxDetGeo.h"
#include "larcore/Geometry/AuxDetGeometry.h"
#include "larcorealg/CoreUtils/NumericUtils.h"

//CLHEP includes
#include "CLHEP/Random/RandomEngine.h"
#include "CLHEP/Random/RandFlat.h"
#include "CLHEP/Random/RandGauss.h"
#include "CLHEP/Random/RandPoisson.h"
#include "CLHEP/Random/RandExponential.h"

//C++ includes
#include <cmath>
#include <map>
#include <set>
#include <vector>
#include <string>
#include <utility>

//ROOT includes
#include "TGeoManager.h"
#include "TGeoNode.h"

//CRT includes
#include "sbnobj/ICARUS/CRT/CRTData.hh"
#include "icaruscode/CRT/CRTUtils/CRTCommonUtils.h"
#include "icaruscode/CRT/CRTUtils/TopCRTTimingTables.h"
#include "icaruscode/Decode/ChannelMapping/IICARUSChannelMap.h"

using std::vector;
using std::pair;
using std::map;
using std::set;
using std::string;
using sim::AuxDetIDE;

namespace icarus {
 namespace crt {
    class CRTDetSimAlg;
 }
}

struct ChanData {
    int channel;
    uint16_t adc;
    uint64_t ts;
};//ChanData

struct Tagger {
    char type;
    int modid;
    string reg; //crt region where FEB is located
    set<int> layerid; //keep track of layers hit accross whole event window
    map<int,int> chanlayer; //map chan # to layer
    vector<pair<ChanData,AuxDetIDE>> data; //time and charge info for each channel > thresh
    vector<pair<ChanData,AuxDetIDE>> subthr; // This is for other activity that does not trigger the event but it is integrated in the readout of the CRT window
};//Tagger


class icarus::crt::CRTDetSimAlg {

 public:

    CRTDetSimAlg(fhicl::ParameterSet const & p, CLHEP::HepRandomEngine& fRandEngine);
    void reconfigure(fhicl::ParameterSet const & p);

    void ClearTaggers();
    //given a vector of AuxDetIDEs, fill a map of tagger objects with intermediate ChannelData + aux info
    void FillTaggers(detinfo::DetectorClocksData const& clockData,
                     const uint32_t adid, const uint32_t adsid, const vector<AuxDetIDE>& ides);
    vector<pair<CRTData, vector<AuxDetIDE>>> CreateData();


 private:

    //fhicl configurable vars
    bool   fVerbose;
    bool   fUltraVerbose;
    double fGlobalT0Offset;    //!< Time delay fit: Gaussian normalization
    double fTDelayNorm;        //!< Time delay fit: Gaussian normalization
    double fTDelayShift;       //!< Time delay fit: Gaussian x shift
    double fTDelaySigma;       //!< Time delay fit: Gaussian width
    double fTDelayOffset;      //!< Time delay fit: Gaussian baseline offset
    double fTDelayRMSGausNorm; //!< Time delay RMS fit: Gaussian normalization
    double fTDelayRMSGausShift;//!< Time delay RMS fit: Gaussian x shift
    double fTDelayRMSGausSigma;//!< Time delay RMS fit: Gaussian width
    double fTDelayRMSExpNorm;  //!< Time delay RMS fit: Exponential normalization
    double fTDelayRMSExpShift; //!< Time delay RMS fit: Exponential x shift
    double fTDelayRMSExpScale; //!< Time delay RMS fit: Exponential scale
    double fQ0;                //!< Average energy deposited for mips in 1cm for charge scaling [GeV]
    double fQPed;              //!< ADC offset for the single-peak peak mean [ADC]
    double fQSlope;            //!< Slope in mean ADC / Npe [ADC]
    double fQRMS;              //!< ADC single-pe spectrum width [ADC]
    uint16_t fQMax;            //!< ADC saturation value [ADC]
    uint16_t fQThresholdC;       //!< ADC charge threshold for CERN system [ADC]
    uint16_t fQThresholdM;       //!< ADC charge threshold for MINOS system [ADC]
    uint16_t fQThresholdD;       //!< ADC charge threshold for DC system [ADC]
    double fTResInterpolator;  //!< Interpolator time resolution [ns]
    double fPropDelay;         //!< Delay in pulse arrival time [ns/m]
    double fPropDelayError;    //!< Delay in pulse arrival time, uncertainty [ns/m]
    double fStripCoincidenceWindow;  //!< Time window for two-fiber coincidence [ns]
    bool   fApplyStripCoinC;   //!< Whether or not to apply coincence between fibers in a strip (c modules only)
    bool   fApplyCoincidenceC; //!< Whether or not to apply coincidence between hits in adjacent layers
    bool   fApplyCoincidenceM; //!< Whether or not to apply coincidence between hits in adjacent layers
    bool   fApplyCoincidenceD; //!< Whether or not to apply coincidence between hits in adjacent layers
    double fLayerCoincidenceWindowC;  //!< Time window for two layer coincidence in a CERN module [ns]
    double fLayerCoincidenceWindowM;  //!< Time window for two layer coincidence between MINOS modules [ns]
    double fLayerCoincidenceWindowD;  //!< Time window for two layer coincidence in a DC module [ns]
    bool   fTopCRTCoincidenceTime;  //!< Top CRT time stamp from the quadruple coincidence (latest of the 4 fibres)
    /// Top CRT data-driven time stamp: true time + sector mask - walk (same tables as the reconstruction) + smearing.
    bool   fTopDDTiming = false;
    /// Top CRT full readout: all 32 channels sampled (pedestal + noise, plus charge within the hold window).
    bool   fTopFullReadout = false;
    std::set<int> fSideFEBsWithSwappedReadout;  //!< single-ended Side FEBs (mac5) with the SiPMs at the strip end opposite to the GDML default
    double fTopPedRMS = 0.;          //!< pedestal (zero-PE) width [ADC]
    double fTopHoldWindow = 50.;     //!< charge integration window around the triggering deposit [ns]
    vector<double> fTopDDWalkEdges;  //!< walk bin edges in ln(faintest channel PE)
    vector<double> fTopDDWalkCorr;   //!< walk correction per bin [ns]
    double fTopDDGlobalShift = 0.;   //!< global shift of the walk table [ns]
    double fTopDDTimeSmear = 0.;     //!< gaussian time resolution [ns]
    vector<double> fTopDDTailQminEdges;  //!< late tail: faintest-fibre charge bin edges [PE]; none = no tail
    vector<double> fTopDDTailTau;        //!< late tail mean [ns] per (q_min bin, distance index 0-7), row-major
    vector<double> fTopDDTailMedian;     //!< median of smearing + tail per cell, subtracted (walk table is a median)
    /// Top CRT ADC response with the per-channel pedestal and gain of the CRT database (as the reconstruction).
    bool   fTopUseDBCalib = true;
    double fQThresholdPEC = 0.;  //!< CERN threshold in PE: (QThresholdC - QPed) / QSlope
    icarusDB::IICARUSChannelMap const* fChannelMap = nullptr;
    mutable set<int> fTopNoDBCalibMacs;  //!< FEBs reported missing from the database
    map<pair<int,int>, double> fTopLYScale;  //!< Top CRT light yield scale per (mac5, channel); default 1
    /// Top CRT light yield per channel from the CRT database [PE/MeV], replacing Q0 and `TopCRTChannelLYScale`.
    bool   fTopUseDBLY = false;
    double fTopTransMean = 1.;            //!< average over the strip width of the sum of the fibre factors
    double fTopLongMean[2] = {1., 1.};    //!< average over the strip length of the longitudinal profile
    /// Top CRT data-driven light sharing between the two fibres of a strip, replacing GetTransAtten().
    bool   fTopTransShare = false;
    vector<double> fTopTSPos;    //!< |u| knots [cm]
    vector<double> fTopTSAsym[2];  //!< a(|u|) at the knots, channels 0-15 and 16-31
    /// Top CRT data-driven longitudinal light profile (relative to the strip centre), per layer.
    bool   fTopLongProf = false;
    vector<double> fTopLPDist;
    vector<double> fTopLPRel[2];
    double fTopLPRefDist = 0.92;  //!< [m] distance of the reference (relative light 1)
    double fTopLightSmear[2] = {0., 0.};  //!< per-hit relative light smearing, channels 0-15 / 16-31
    double fTopTSNorm = 1.;      //!< sum of the two fibre factors; <= 0: sum of GetTransAtten() (position dependent)
    bool   fUseEdep;  //!< Use the true G4 energy deposited, assume mip if false.
    double fDeadTime; //!< Dead Time inherent in the front-end electronics
    double fBiasTime; //!< Hard cut off for follow-up hits after primary trigger to bias ADC level
    bool   fUseBirks; //!< Whether or not to apply Birks' quenching to light output
    double fKbirks;   //!< Birks' constant [cm/MeV]

    //bookkeeping / stats vars
    int fNsim_m, fNsim_d, fNsim_c; //number of strips in each subsystem with deposited energy
    int fNchandat_m, fNchandat_d, fNchandat_c; //number of SiPM channel signals above threshold
    int fNmissthr_c, fNmissthr_d, fNmissthr_m; //number of channel signals below threshold
    int fNmiss_strcoin_c; //number of channel signals missed due to no fiber-fiber coincidence in a cern strip
    int fNdual_m; //number of energy deposits producing signals above threshold at both ends of a minos strip
    bool fHasFilledTaggers;

    map<int,int> fRegCounts;
    set<int> fRegions;

    CRTCommonUtils* fCrtutils;
    CLHEP::HepRandomEngine& fRandEngine;

    // A list of hit taggers, before any coincidence requirement (mac5 -> tagger)
    map<uint8_t, Tagger> fTaggers;

    pair<double,double> GetTransAtten(const double pos); //only applies to CERN modules
    double GetLongAtten(const double dist) const; //MINOS model applied to all modules for now

    /**
     * Get the channel trigger time relative to the start of the MC event.
     *
     * @param engine The random number generator engine
     * @param clock The clock to count ticks on
     * @param t0 The starting time (which delay is added to)
     * @param npe Number of observed photoelectrons
     * @param r Distance between the energy deposit and strip readout end [mm]
     * @return Trigger clock ticks at this true hit time
     */
    uint64_t GetChannelTriggerTicks(detinfo::ElecClock& clock,
                                  double t0, float npeMean, float r);

    /// Top CRT time stamp from the FEB quadruple coincidence; `tfallback` if a layer has no strip with both fibres.
    uint64_t TopCoincidenceTime(const vector<ChanData>& data, const map<int,int>& chanlayer,
                                uint64_t tfallback) const;

    /// Top CRT data-driven time stamp (strips with max PE per layer, as the reconstruction); `tfallback` if none.
    uint64_t TopDataDrivenTime(int mac5, const vector<ChanData>& data, const vector<AuxDetIDE>& ides,
                               uint64_t tfallback);

    /// Top CRT channel ADC calibration { pedestal [ADC], gain [ADC/PE] }: database or nominal.
    pair<double,double> TopChannelCalib(int mac5, int channel) const;
    /// Top CRT data-driven fibre factors { channel 2k, channel 2k+1 } at position `u` across the strip.
    pair<double,double> TopTransverseSharing(double u, int strip) const;
    /// Top CRT channel light yield scale (1 if not configured).
    double TopChannelLYScale(int mac5, int channel) const;
    /// Top CRT channel light yield from the database [PE/MeV]; throws if missing.
    double TopChannelLightYield(int mac5, int channel) const;
    /// Top CRT longitudinal light profile at `dist` [m] from the SiPM (group 0: channels 0-15, 1: 16-31).
    double TopLongProfile(double dist, int group) const;

    CRTData  FillCRTData(uint8_t mac, uint32_t entry, uint64_t t0, uint64_t ts1, uint16_t adc[32]);
    ChanData FillChanData(int channel, uint16_t adc, uint64_t ts);
    void FillAdcArr(const vector<ChanData>& data, uint16_t arr[32]);
    /// Top CRT full readout (`fTopFullReadout`): ADC of the 32 channels of a CERN module readout.
    void FillTopAdcArr(int mac5, const vector<ChanData>& data, const vector<AuxDetIDE>& ides,
                       Tagger const& tagger, uint16_t arr[64]);
};

#endif
