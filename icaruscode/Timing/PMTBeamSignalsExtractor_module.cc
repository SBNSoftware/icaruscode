////////////////////////////////////////////////////////////////////////
/**
 * @file icaruscode/Timing/PMTBeamSignalsExtractor_module.cc
 * @brief `icarus::timing::PMTBeamSignalsExtractor` producer module.
 * @author Matteo Vicenzi (mvicenzi@bnl.gov)
 * @date  Sun Feb 11 11:37:14 2024
 **/
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "art_root_io/TFileService.h"

#include "sbnobj/Common/Trigger/ExtraTriggerInfo.h"
#include "icaruscode/Decode/ChannelMapping/IICARUSChannelMap.h"
#include "icaruscode/IcarusObj/PMTWaveformTimeCorrection.h"
#include "sbnobj/Common/PMT/Data/PMTBeamSignal.hh"
#include "icaruscode/Timing/Tools/PulseStartExtractor.h"
#include "lardataalg/DetectorInfo/DetectorTimingTypes.h" // electronics_time
#include "lardataalg/Utilities/quantities/spacetime.h"
#include "lardataobj/RawData/OpDetWaveform.h"
#include "lardataobj/RawData/TriggerData.h"

#include "TTree.h"
#include "TMath.h"

#include <memory>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <utility>
#include <cstddef>
#include <array>
#include <cmath>
#include <unordered_set>

namespace icarus::timing
{
  class PMTBeamSignalsExtractor;
}

/**
 * @brief Extracts RWM and EW times from special waveforms.
 *
 * This module extracts the RWM and EW from the waveforms recorded in the
 * spare PMT channels and associates these times with all the channels
 * in the same PMT readout crate.
 *
 * Input parameters
 * ------------------------
 *
 * This modules requires the following products:
 *
 * * `TriggerLabel` (input tag): tag for the `sbn::ExtraTriggerInfo`
 *    data product. This is required to check if it's a beam event or not.
 * * `RWMlabel` (input tag): tag for the `std::vector<raw::OpDetWaveform>`
 *    product containing the RWM special waveforms.
 * * `EWlabel` (input tag): tag for the `std::vector<raw::OpDetWaveform>`
 *    product containign the EW special waveforms.
 * *  `TriggerCorrectionLabel` (input tag): tag for the
 *    std::vector<icarus::timing::PMTWaveformTimeCorrection> product that
 *    stores the channel-by-channel waveform timing corrections
 * *  `BoardSetup` (fhicl parameter set): description of the current
 *    V1730 setup from `CAEN_V1730_setup_icarus.fcl` mapping the special signals.
 *    It is meant to be the same configuration as used by the PMT decoding
 *    (see `BoardSetup` configuration parameter in `icarus::DaqDecoderICARUSPMT`).
 * *  `TimeExtractionMethod` (string): pulse start time extraction method. 
 *     @see icarus::timing::PulseStartExtractor for details and options.
 * *  `ADCThreshold` (int): detection threshold to avoid cross-talk
 *    noise if one signal is missing from its waveform.
 * *  `ApplyPhaseFiltering` (bool): if true, classify the clock phase of each
 *    board recording a special signal using the consensus among all crates
 *    (see "Board phase classification" below), correct the signal times for it
 *    and store the phase of each board in the output.
 * *  `PhaseTolerance` (double, default 0.003): maximum distance [&micro;s] of a
 *    signal from a whole number of ticks away from the consensus for its board
 *    phase to be considered known.
 * *  `MinValidCrates` (unsigned int, default 6): minimum number of crates with a
 *    valid signal needed to build the consensus.
 * *  `SubstituteMissing` (bool, default true): if a crate is missing its signal
 *    while enough other crates have one, use the consensus time for that crate.
 * *  `DebugTree` (bool): flag to produce plain ROOT tree for debugging.
 * *  `SaveWaveforms` (bool): flag to save full waveforms in the debug tree.
 *
 * Signal timing extraction
 * -------------------------
 *
 * The RWM/EW signals are expected to be a sharp square wave in negative
 * polarity. The time of the correction is based on the front side of that wave.
 * The extraction is perfomed by `icarus::timing::PulseStartExtractor` by
 * specifying one of the available extraction methods (constant-fraction discrimination,
 * interpolated constant-fraction discrimination, logistic function fit) and an ADC
 * threshold for the signal identification.
 * @see `icarus::timing::PulseStartExtractor` for details.
 *
 * The extracted times are then corrected using the standard waveform time corrections
 * based on the digitized trigger signals (`icarus::timing::PMTWaveformTimeCorrection`).
 * After this step, times should match between crates apart from small, stable
 * offsets (about 1 ns) and the fit resolution.
 *
 * Phase filtering and correction
 * ---------------------------
 *
 * Unfortunately, some PMT digitizer boards latch the trigger one clock tick (8 ns) off,
 * intermittently and event by event. As a result, the phase added via the cable corrections
 * might not be enough for all events becuase it is static (per-run).
 * By enabling by `ApplyPhaseFiltering`, the phase of each board recording a special signal is
 * decided event by event, using the redundancy of the 8 crates. 
 * Board A of each crate defines the time reference of the crate (its phase is 0 by definition);
 * the RWM and EW signals are recorded by boards C and B respectively, and their phases are
 * classified independently for each kind of signal:
 *
 *  1. if fewer than `MinValidCrates` crates have a valid signal, the phase of
 *     all the boards is unknown and nothing is changed;
 *  2. the reference is the lower median of the valid signal times of all
 *     crates (both cryostats: several crates of the same cryostat may be
 *     shifted together). The lower median picks the unshifted state even when
 *     half of the crates are shifted;
 *  3. each board phase is `k = round((t - ref) / 8 ns)` board clock ticks; it is
 *     considered known only if `|k| <= 1` and the remainder is smaller than
 *     `PhaseTolerance`, otherwise the signal is left as measured;
 *  4. the signal time is corrected by exactly `k` ticks, so that it is
 *     expressed in the crate reference;
 *  5. a crate missing its signal is assigned (if `SubstituteMissing`) the
 *     median of the signals with `k = 0`; the phase of its board is unknown.
 *
 * The phase of the board reading each PMT channel is stored in the output
 * (`sbn::timing::PMTBeamSignal::boardTimeShift`, `0` if unknown), with the
 * same value in the RWM and EW collections. Since the phase is also 
 * needed on the hits, these products shoudl also be passed to 
 * `icarus::OpHitTimingCorrection` which reads it and applies it 
 * to the optical hit times.
 *
 *
 * Output products
 * -------------------------
 *
 * This modules produces two `std::vector<sbn::timing::PMTBeamSignal>`
 * with 360 elements each, representing the relevant RWM or EW time for
 * the corresponding PMT channel. When the discrimination algorithm decides
 * the "peak" on a waveform to be noise, the corresponding entries are placed
 * into the vector with an invalid value (`isValid()` returns `false`,
 * but the identification data fields are correctly set).
 *
 * Each element stores the steps of the signal time extraction for the crate
 * of its channel: the `sample` found, the `rawTime` it converts to (with the
 * trigger correction), the `tickPhase` of the board recording the signal and
 * the final `absTime` (`relTime` relative to the trigger) after phase
 * filtering; and the phase of the board reading the channel (`boardTimeShift`).
 *
 * If the event is offbeam, these vectors are produced empty.
 *
 * 
 * Debugging tree
 * ---------------
 *
 * The debugging tree, enabled by `DebugTree`, contains both Early Warning (EW) signals,
 * named after the instance name of `EWlabel`, and Resistive Wall Monitor (RWM) signals,
 * named after the instance name of `RWMlabel`. Each entry in the tree represents what a
 * PMT crate sees in an event (thus, typically for ICARUS there are 8 entries per event).
 * The content of an entry includes:
 *   * `run`, `event`: identifier of the run/event.
 *   * `timestamp`: timestamp of the event (in UTC), truncated at the second.
 *   * `n_crates`: number of crates with special signals in the event.
 *   * `crate`: string identifier for the PMT crate (eg, EE-BOT).
 *   * `rmw_channel`: special RWM channel number assigned to this signal.
 *   * `rwm_wfstart`: (uncorrected) RWM waveform time start.
 *   * `rwm_sample`: the sample number in the RWM waveform at which the signal was found.
 *   * `rwm_utime_abs`: uncorrected RWM signal time [&micro;s].
 *   * `rwm_itime_abs`: intermediate (corrected) RWM signal time [&micro;s].
 *   * `rwm_time_abs`:  corrected and adjusted RWM signal time [&micro;s].
 *   * `rwm_time`: corrected and adjusted RWM signal time (relative to the trigger time) [&micro;s].
 *   * `rwm_phase_k`: phase of the board recording the RWM signal [ticks] (-99 if unknown).
 *   * `rwm_resid`: residual of the corrected RWM time from the consensus [&micro;s].
 *   * `rwm_nsize` (only if `SaveWaveforms` is set): number of samples in RWM waveform.
 *   * `rwm_wf` (only if `SaveWaveforms` is set): full RWM waveform.
 *   * `ew_channel`: special EW channel number assigned to this signal.
 *   * `ew_wfstart`: (uncorrected) EW waveform time start.
 *   * `ew_sample`: the sample number in the EW waveform at which the signal was found.
 *   * `ew_utime_abs`: uncorrected EW signal time [&micro;s].
 *   * `ew_itime_abs`: intermediate (corrected) EW signal time [&micro;s].
 *   * `ew_time_abs`:  corrected and adjusted EW signal time [&micro;s].
 *   * `ew_time`: corrected and adjusted EW signal time (relative to the trigger time) [&micro;s].
 *   * `ew_phase_k`: phase of the board recording the EW signal [ticks] (-99 if unknown).
 *   * `ew_resid`: residual of the corrected EW time from the consensus [&micro;s].
 *   * `ew_nsize` (only if `SaveWaveforms` is set): number of samples in EW waveform.
 *   * `ew_wf` (only if `SaveWaveforms` is set): full EW waveform.
 */

class icarus::timing::PMTBeamSignalsExtractor : public art::EDProducer
{
public:
  explicit PMTBeamSignalsExtractor(fhicl::ParameterSet const &pset);

  // process waveforms
  void extractBeamSignalTime(art::Event &e, art::InputTag const &label);

  // classify the clock phase of the boards recording the signals
  // based on the consensus among crates
  void classifyBoardPhases(std::string const &l);

  // associate times to PMT channels
  void associateBeamSignalsToChannels(art::InputTag const &label);

  // trigger-hardware timing correction
  double getTriggerCorrection(unsigned int channel) const;

  // quick mapping conversions
  std::string getDigitizerLabel(unsigned int channel) const;
  std::string getCrate(unsigned int channel) const;

  // unpack the V1730 special channels settings in a useful way
  static std::map<int, std::string> extractBoardBySpecialChannel(std::vector<fhicl::ParameterSet> const &setup);

  // fill debug trees
  void fillDebugTree();

  // Plugins should not be copied or assigned.
  PMTBeamSignalsExtractor(PMTBeamSignalsExtractor const &) = delete;
  PMTBeamSignalsExtractor(PMTBeamSignalsExtractor &&) = delete;
  PMTBeamSignalsExtractor &operator=(PMTBeamSignalsExtractor const &) = delete;
  PMTBeamSignalsExtractor &operator=(PMTBeamSignalsExtractor &&) = delete;

  void beginJob() override;
  void beginRun(art::Run &run) override;
  void produce(art::Event &e) override;

private:
  /// Channel mappping
  icarusDB::IICARUSChannelMap const &fChannelMap;
  /// Save plain ROOT TTree for debugging
  bool const fDebugTree;
  /// Save raw waveforms in debug TTrees
  bool const fSaveWaveforms;
  /// Trigger instance label
  art::InputTag const fTriggerLabel;
  /// RWM waveform instance label
  art::InputTag const fRWMlabel;
  /// EW waveform instance label
  art::InputTag const fEWlabel;
  /// Trigger-hardware correction instance
  art::InputTag const fTriggerCorrectionLabel;
  /// Manager for pulse start extraction
  icarus::timing::PulseStartExtractor const fPulseStartExtractor;
  /// Special channel to board association in a map
  std::map<int, std::string> const fBoardBySpecialChannel;
  /// Apply board phase classification and substitution of missing signals
  bool const fApplyPhaseFiltering;
  /// Tolerance on the distance from a whole number of ticks [&micro;s]
  double const fPhaseTolerance;
  /// Minimum number of crates with valid signals to build the consensus
  unsigned int const fMinValidCrates;
  /// Use consensus time for crates missing the signal
  bool const fSubstituteMissing;

  /// Special value for unknown board phase
  static constexpr int kUnknownPhase = sbn::timing::NoPhase;
  /// Largest board phase (in ticks) that is accepted
  static constexpr int kMaxPhaseTicks = 1;

  /// PMT sample duration [&micro;s]
  static constexpr double fPMTsamplingTick = 0.002;
  /// PMT board clock tick [&micro;s]: the board phase is a whole number of these
  static constexpr double fPhaseTickPeriod = 0.008;
  /// Number of PMT channels
  static constexpr std::size_t fNPMTChannels = 360;

  std::vector<icarus::timing::PMTWaveformTimeCorrection> fCorrections;
  std::map<std::string, int> fBoardEffFragmentID;
  double ftriggerTime;

  // output TTrees
  TTree* fOutTree;
  // event info
  int m_run;
  int m_event;
  int m_timestamp;
  int m_n_crates;
  std::string m_crate;
  // rwm signal info
  unsigned int m_rwm_channel;
  double m_rwm_wfstart;
  double m_rwm_sample;
  double m_rwm_time;
  double m_rwm_time_abs;
  double m_rwm_utime_abs;
  double m_rwm_itime_abs;
  int m_rwm_phase_k;
  double m_rwm_resid;
  std::size_t m_rwm_nsize;
  std::vector<short> m_rwm_wf;
  // ew signal info
  unsigned int m_ew_channel;
  double m_ew_wfstart;
  double m_ew_sample;
  double m_ew_time;
  double m_ew_time_abs;
  double m_ew_utime_abs;
  double m_ew_itime_abs;
  int m_ew_phase_k;
  double m_ew_resid;
  std::size_t m_ew_nsize;
  std::vector<short> m_ew_wf;

  /// Struct for storing data
  struct SignalData {
    unsigned int channel;
    std::string diglabel;
    std::string crate;
    double wfstart;
    double sample;
    double utime_abs;
    double itime_abs;
    double time_abs;
    double time;
    std::vector<short> wf;
    int phase_k = kUnknownPhase;        ///< board phase [ticks]
    double resid = sbn::timing::NoTime; ///< residual from consensus [us]
  };

  // prepare pointers for data products
  using BeamSignalCollection = std::vector<sbn::timing::PMTBeamSignal>;
  using BeamSignalCollectionPtr = std::unique_ptr<BeamSignalCollection>;

  std::map<std::string, std::map<std::string, SignalData>> fBeamSignals;
  std::map<std::string, BeamSignalCollectionPtr> fSignalCollection;
  /// Phase shift [us] of the boards in the current event, by digitizer label
  /// (e.g. WW-TOP-C). Boards not in the map have no shift.
  std::map<std::string, double> fBoardTimeShift;
};

// -----------------------------------------------------------------------------

icarus::timing::PMTBeamSignalsExtractor::PMTBeamSignalsExtractor(fhicl::ParameterSet const &pset)
    : EDProducer{pset},
      fChannelMap(*(art::ServiceHandle<icarusDB::IICARUSChannelMap const>{})),
      fDebugTree(pset.get<bool>("DebugTree")),
      fSaveWaveforms(pset.get<bool>("SaveWaveforms")),
      fTriggerLabel(pset.get<art::InputTag>("TriggerLabel")),
      fRWMlabel(pset.get<art::InputTag>("RWMlabel")),
      fEWlabel(pset.get<art::InputTag>("EWlabel")),
      fTriggerCorrectionLabel(pset.get<art::InputTag>("TriggerCorrectionLabel")),
      fPulseStartExtractor{ icarus::timing::stringToExtractionMethod.at(pset.get<std::string>("TimeExtractionMethod")), 
                            pset.get<double>("ADCThreshold")},
      fBoardBySpecialChannel(extractBoardBySpecialChannel(pset.get<std::vector<fhicl::ParameterSet>>("BoardSetup"))),
      fApplyPhaseFiltering(pset.get<bool>("ApplyPhaseFiltering")),
      fPhaseTolerance(pset.get<double>("PhaseTolerance", 0.003)),
      fMinValidCrates(pset.get<unsigned int>("MinValidCrates", 6)),
      fSubstituteMissing(pset.get<bool>("SubstituteMissing", true))
{
  // Call appropriate consumes<>() functions here.
  consumes<std::vector<raw::OpDetWaveform>>(fEWlabel);
  consumes<std::vector<raw::OpDetWaveform>>(fRWMlabel);

  // Call appropriate produces<>() functions here.
  produces<std::vector<sbn::timing::PMTBeamSignal>>("RWM");
  produces<std::vector<sbn::timing::PMTBeamSignal>>("EW");
}

// -----------------------------------------------------------------------------

void icarus::timing::PMTBeamSignalsExtractor::beginJob()
{
  // prepare outupt TTree if requested
  if (!fDebugTree)
    return;

  art::ServiceHandle<art::TFileService> tfs;
  std::string name = fRWMlabel.instance() + "_" + fEWlabel.instance() + "_tree";
  std::string desc = fRWMlabel.instance() + " " + fEWlabel.instance() + " info";
  fOutTree = tfs->make<TTree>(name.c_str(), desc.c_str());
  fOutTree->Branch("run", &m_run);
  fOutTree->Branch("event", &m_event);
  fOutTree->Branch("timestamp", &m_timestamp);
  fOutTree->Branch("n_crates", &m_n_crates);
  fOutTree->Branch("crate", &m_crate);
  fOutTree->Branch("rwm_channel", &m_rwm_channel);
  fOutTree->Branch("rwm_wfstart", &m_rwm_wfstart);
  fOutTree->Branch("rwm_sample", &m_rwm_sample);
  fOutTree->Branch("rwm_utime_abs", &m_rwm_utime_abs);
  fOutTree->Branch("rwm_itime_abs", &m_rwm_itime_abs);
  fOutTree->Branch("rwm_time_abs", &m_rwm_time_abs);
  fOutTree->Branch("rwm_time", &m_rwm_time);
  fOutTree->Branch("rwm_phase_k", &m_rwm_phase_k);
  fOutTree->Branch("rwm_resid", &m_rwm_resid);
  fOutTree->Branch("ew_channel", &m_ew_channel);
  fOutTree->Branch("ew_wfstart", &m_ew_wfstart);
  fOutTree->Branch("ew_sample", &m_ew_sample);
  fOutTree->Branch("ew_utime_abs", &m_ew_utime_abs);
  fOutTree->Branch("ew_itime_abs", &m_ew_itime_abs);
  fOutTree->Branch("ew_time_abs", &m_ew_time_abs);
  fOutTree->Branch("ew_time", &m_ew_time);
  fOutTree->Branch("ew_phase_k", &m_ew_phase_k);
  fOutTree->Branch("ew_resid", &m_ew_resid);

  // add std::vector with full waveforms
  // this can quickly make the TTrees quite heavy
  if (fSaveWaveforms)
  {
    fOutTree->Branch("rwm_nsize", &m_rwm_nsize);
    fOutTree->Branch("rwm_wf", &m_rwm_wf);
    fOutTree->Branch("ew_nsize", &m_ew_nsize);
    fOutTree->Branch("ew_wf", &m_ew_wf);
  }
}

// -----------------------------------------------------------------------------

void icarus::timing::PMTBeamSignalsExtractor::beginRun(art::Run &run)
{
  // pre-save the association between digitizer_label and effective fragment ID
  // needs to be done at the begin of each run in case mapping changed
  fBoardEffFragmentID.clear();

  for (unsigned int fragid = 0; fragid < fChannelMap.nPMTfragmentIDs(); fragid++)
  {
    auto const &pmtinfo = fChannelMap.getPMTchannelInfo(fragid)[0]; // pick first pmt on board
    fBoardEffFragmentID[pmtinfo.digitizerLabel] = fragid;
  }
}

// -----------------------------------------------------------------------------

void icarus::timing::PMTBeamSignalsExtractor::produce(art::Event &e)
{

  // initialize the data products
  fBeamSignals.clear();
  fBoardTimeShift.clear();
  fSignalCollection[fRWMlabel.instance()] = std::make_unique<BeamSignalCollection>();
  fSignalCollection[fEWlabel.instance()] = std::make_unique<BeamSignalCollection>();

  // extract meta event information
  m_run = e.id().run();
  m_event = e.id().event();
  m_timestamp = e.time().timeHigh();                                                         // precision to the second
  ftriggerTime = e.getProduct<std::vector<raw::Trigger>>(fTriggerLabel).at(0).TriggerTime(); // us

  // this module should run on beam-only events
  // check the current beam gate
  auto const &triggerInfo = e.getProduct<sbn::ExtraTriggerInfo>(fTriggerLabel);
  sbn::triggerSource const gateType = triggerInfo.sourceType;

  switch (gateType)
  {
  case sbn::triggerSource::BNB:
    break;
  case sbn::triggerSource::NuMI:
    break;
  default:
    mf::LogTrace("PMTBeamSignalsExtractor") << "Skipping offbeam gate '" << name(gateType) << "'";
    e.put(std::move(fSignalCollection[fRWMlabel.instance()]), "RWM");
    e.put(std::move(fSignalCollection[fEWlabel.instance()]), "EW");
    return;
  }

  // reside the collections to match the expected 360 PMT channels
  // this is to avoid dynamic resizing later on
  for (auto &collection : fSignalCollection)
    collection.second->resize(fNPMTChannels);

  // get the trigger-hardware corrections that are applied on all signal waveforms
  // if EW or RWM is to be compared to the PMT signals, it must be applied on them as well
  // it also takes care of board-to-board offsets (see SBN-doc-34631, slide 5)
  // Note: this is a vector of 360 elements, one correction for each signal channel
  fCorrections = e.getProduct<std::vector<icarus::timing::PMTWaveformTimeCorrection>>(fTriggerCorrectionLabel);
  std::size_t ntrig = fCorrections.size();

  if (ntrig < 1)
    mf::LogError("PMTBeamSignalsExtractor") << "Not found PMTWaveformTimeCorrections with label '"
                                            << fTriggerCorrectionLabel.instance() << "'";
  else if (ntrig < fNPMTChannels)
    mf::LogError("PMTBeamSignalsExtractor") << "Missing " << fNPMTChannels - ntrig << " PMTWaveformTimeCorrections with label '"
                                            << fTriggerCorrectionLabel.instance() << "'";

  // now the main course: getting EW and RWM waveforms
  // information is stored by PMT crate name
  extractBeamSignalTime(e, fRWMlabel);
  extractBeamSignalTime(e, fEWlabel);

  // decide the clock phase of the boards recording the signals
  // using the consensus from all the crates, and correct the signal times;
  // boards are identified by their physical digitizer label,
  // so this is not affected by the cable swap below
  if (fApplyPhaseFiltering)
  {
    classifyBoardPhases(fRWMlabel.instance());
    classifyBoardPhases(fEWlabel.instance());
  }

  // fix the cable swap for part of Run 2 right here!!
  // see SBN-doc-34631 for details
  if (gateType == sbn::triggerSource::BNB && m_run > 9704 && m_run < 11443)
    std::swap(fBeamSignals[fRWMlabel.instance()], fBeamSignals[fEWlabel.instance()]);

  if (fDebugTree) fillDebugTree();

  // associating the proper RWM and EW time to each PMT channel
  // collections are vectors of 360 elements (one value for each channel)
  associateBeamSignalsToChannels(fRWMlabel);
  associateBeamSignalsToChannels(fEWlabel);

  // place data products in the stream
  e.put(std::move(fSignalCollection[fRWMlabel.instance()]), "RWM");
  e.put(std::move(fSignalCollection[fEWlabel.instance()]), "EW");
}

// -----------------------------------------------------------------------------

void icarus::timing::PMTBeamSignalsExtractor::extractBeamSignalTime(art::Event &e, art::InputTag const &label)
{

  std::string const &l = label.instance();
  auto const &waveforms = e.getProduct<std::vector<raw::OpDetWaveform>>(label);
  int n_channels = waveforms.size();

  if (n_channels < 1)
    mf::LogError("PMTBeamSignalsExtractor") << "Not found raw::OpDetWaveform with label '" << label.encode() << "'";
  else if (n_channels < 8)
    mf::LogError("PMTBeamSignalsExtractor") << "Missing " << 8 - n_channels << " raw::OpDetWaveform with label '"
                                            << label.encode() << "'";

  m_rwm_wf.clear();
  m_ew_wf.clear();

  // get the start sample of the signals, one instance per PMT crate
  // threshold is used to skip spikes from electric crosstalk see SBN-doc-34928, slides 4-5.
  // if no signal is found, set time to sbn::timing::NoTime
  for (auto const &wave : waveforms)
  {

    detinfo::timescales::electronics_time tstart = util::quantities::points::microsecond{wave.TimeStamp()};

    unsigned int channel = wave.ChannelNumber();
    double wfstart = tstart.value();
    std::string crate = getCrate(channel);

    // if nothing is found, first sample is returned (0)
    double sample = fPulseStartExtractor.extractStart(wave.Waveform());
    if (sample < 1){
      sample = sbn::timing::NoSample;
      mf::LogTrace("PMTBeamSignalsExtractor") << "No " << label.encode() << " signal found in channel " << channel
                                              << " (crate " << crate << ")";
    }

    double utime_abs = (sample != sbn::timing::NoSample) ? tstart.value() + fPMTsamplingTick * sample : sbn::timing::NoTime;
    double itime_abs = (sample != sbn::timing::NoSample) ? utime_abs + getTriggerCorrection(channel) : sbn::timing::NoTime;
    double itime = (sample != sbn::timing::NoSample) ? itime_abs - ftriggerTime : sbn::timing::NoTime;

    // store signal information, final time might be updated later
    SignalData beamTime{channel, getDigitizerLabel(channel), crate, wfstart, sample, utime_abs, itime_abs, itime_abs, itime,
                        fSaveWaveforms ? wave.Waveform() : std::vector<short>{}};
    fBeamSignals[l].emplace(crate, std::move(beamTime));
  }
}

// -----------------------------------------------------------------------------

void icarus::timing::PMTBeamSignalsExtractor::classifyBoardPhases(std::string const &l)
{

  auto &signals = fBeamSignals[l];

  // collect the valid (non-missing) signal times from all crates
  std::vector<double> valid;
  for (auto const &[crate, signal] : signals)
    if (signal.sample != sbn::timing::NoSample)
      valid.push_back(signal.itime_abs);

  // not enough signals for a consensus: phases are unknown, times unchanged
  if (valid.size() < fMinValidCrates)
  {
    mf::LogTrace("PMTBeamSignalsExtractor") << "Only " << valid.size() << " valid " << l
                                            << " signals: board phases not classified";
    return;
  }

  // pass 1: reference from the lower median of all crates (both cryostats);
  // the lower median is always one of the signals, and it stays in the
  // unshifted group even if half of the crates are shifted by +1 tick
  auto const mid = valid.begin() + (valid.size() - 1) / 2;
  std::nth_element(valid.begin(), mid, valid.end());
  double const ref = *mid;

  std::vector<double> inPhase; // signals with k = 0, for the pass-2 reference
  for (auto &[crate, signal] : signals)
  {
    if (signal.sample == sbn::timing::NoSample)
      continue;

    double const dt = signal.itime_abs - ref;
    int const k = static_cast<int>(std::lround(dt / fPhaseTickPeriod));
    double const remainder = dt - k * fPhaseTickPeriod;

    if (std::abs(k) > kMaxPhaseTicks || std::fabs(remainder) >= fPhaseTolerance)
    {
      // not a whole number of ticks away: leave it as measured
      mf::LogWarning("PMTBeamSignalsExtractor") << "Unknown phase for board " << signal.diglabel
                                                << " (" << l << " signal " << dt * 1e3 << " ns from consensus)"
                                                << " in event " << m_event;
      signal.phase_k = kUnknownPhase;
      continue;
    }

    // correct by exactly k ticks: the reference does not enter the corrected time
    double const shift = k * fPhaseTickPeriod;
    signal.phase_k = k;
    signal.time_abs = signal.itime_abs - shift;
    signal.time = signal.time_abs - ftriggerTime;
    fBoardTimeShift[signal.diglabel] = shift;

    if (k == 0)
      inPhase.push_back(signal.itime_abs);
  }

  // pass 2: refined reference from the crates in phase (QA and substitution only);
  // never empty, since the pass-1 reference is itself one of them
  double const ref2 = inPhase.empty() ? ref : TMath::Median(inPhase.size(), inPhase.data());

  for (auto &[crate, signal] : signals)
  {
    if (signal.sample == sbn::timing::NoSample)
    {
      // missing signal in this crate, while most other crates have it
      if (fSubstituteMissing)
      {
        signal.time_abs = ref2;
        signal.time = ref2 - ftriggerTime;
      }
      continue;
    }
    signal.resid = signal.time_abs - ref2;
  }
}

// -----------------------------------------------------------------------------

std::map<int, std::string> icarus::timing::PMTBeamSignalsExtractor::extractBoardBySpecialChannel(
    std::vector<fhicl::ParameterSet> const &setup)
{

  // map from special PMT channel to corresponding board
  std::map<int, std::string> boardBySpecialChannel;

  // unpack the V1730 special channels settings in a useful way
  for (fhicl::ParameterSet const &s : setup)
  {
    auto const &innerSet = s.get<std::vector<fhicl::ParameterSet>>("SpecialChannels");
    boardBySpecialChannel[innerSet[0].get<int>("Channel")] = s.get<std::string>("Name");
  }

  return boardBySpecialChannel;
}

// -----------------------------------------------------------------------------

std::string icarus::timing::PMTBeamSignalsExtractor::getDigitizerLabel(unsigned int channel) const
{

  // get the board name, convert to digitizer_label
  std::string board = fBoardBySpecialChannel.at(channel); // eg. icaruspmtewtop02

  std::string head = "icaruspmt";
  char letter = board.back() - '1' + 'A'; // converts 01,02,03 to A,B,C

  board.erase(board.find(head), head.size());                           // eg. ewtop02
  std::transform(board.begin(), board.end(), board.begin(), ::toupper); // eg. EWTOP02
  board.insert(2, 1, '-');                                              // insert dash at position 2, e.g: EW-TOP02
  board.insert(6, 1, '-');                                              // insert dash at position 6, e.g: EW-TOP-02

  return board.substr(0, board.size() - 2) + letter; // e.g: EW-TOP-B
}

// -----------------------------------------------------------------------------

std::string icarus::timing::PMTBeamSignalsExtractor::getCrate(unsigned int channel) const
{

  std::string digitizer_label = getDigitizerLabel(channel);
  return digitizer_label.substr(0, digitizer_label.size() - 2);
}

// -----------------------------------------------------------------------------

double icarus::timing::PMTBeamSignalsExtractor::getTriggerCorrection(unsigned int channel) const
{

  std::string digitizer_label = getDigitizerLabel(channel);

  // trigger-hardware corrections are shared by all channels on the same board
  // we can pick the first channel on the desired board
  int fragID = fBoardEffFragmentID.at(digitizer_label);
  auto pmtinfo = fChannelMap.getPMTchannelInfo(fragID)[0]; // pick first ch on board
  int pmtch = pmtinfo.channelID;

  // trigger-hardware correction are in order
  // index of vector is pmtch
  return fCorrections.at(pmtch).startTime;
}

// -----------------------------------------------------------------------------

void icarus::timing::PMTBeamSignalsExtractor::associateBeamSignalsToChannels(art::InputTag const &label)
{

  std::string const &l = label.instance();

  // loop through the signals which are one per PMT crate
  // for each crate, find the corresponding digitizers
  for (auto const &signal : fBeamSignals[l])
  {

    // convert SignalData into sbn::timing::PMTBeamSignal
    // (time is already corrected for the phase of the board recording it)
    sbn::timing::PMTBeamSignal beamTime;
    beamTime.specialChannel = signal.second.channel;
    beamTime.digitizerLabel = signal.second.diglabel;
    beamTime.crate = signal.first;
    beamTime.sample = signal.second.sample;
    beamTime.rawTime = signal.second.itime_abs;  // before phase filtering
    beamTime.tickPhase = signal.second.phase_k;  // phase of the board recording the signal
    beamTime.absTime = signal.second.time_abs;   // after phase filtering
    beamTime.relTime = signal.second.time;

    // build the PMT digitizer labels that live in this crate
    // then convert it into fragment id
    std::array const letters{"-A", "-B", "-C"};
    for (auto letter : letters)
    {

      std::string digitizer_label = signal.first + letter;
      int fragID = fBoardEffFragmentID[digitizer_label];

      // the phase is a property of the board reading the PMT channel,
      // independently of the signal: same values in RWM and EW collections
      sbn::timing::PMTBeamSignal boardTime = beamTime;
      if (auto const it = fBoardTimeShift.find(digitizer_label); it != fBoardTimeShift.end())
        boardTime.boardTimeShift = it->second;

      // use the fragment id to access the PMT channels
      // mapping works via fragment id (it's very annoying..)
      // loop through the PMT channels and set their RWM/EW time
      for (auto pmtinfo : fChannelMap.getPMTchannelInfo(fragID))
      {

        std::size_t channel = pmtinfo.channelID;
        // collections are resized to fNPMTChannels
        // always room in the collection (channel -> vector index)
        fSignalCollection[l]->at(channel) = boardTime;

      } // for each channel
    } // for each board
  } // for each crate
}

// -----------------------------------------------------------------------------

void icarus::timing::PMTBeamSignalsExtractor::fillDebugTree()
{
  
  auto RWMSignals = fBeamSignals[fRWMlabel.instance()];
  auto EWSignals = fBeamSignals[fEWlabel.instance()];

  std::unordered_set<std::string> crates;
  for (const auto& [crate, _] : RWMSignals ) crates.insert(crate);
  for (const auto& [crate, _] : EWSignals ) crates.insert(crate);

  m_n_crates = crates.size();
  
  for (const auto& crate : crates)
  {
    auto itRWM = RWMSignals.find(crate);
    auto itEW = EWSignals.find(crate);
    m_crate = crate;

    if (itRWM != RWMSignals.end()) 
    {
      m_rwm_channel   = itRWM->second.channel;
      m_rwm_wfstart   = itRWM->second.wfstart;
      m_rwm_sample    = itRWM->second.sample;
      m_rwm_utime_abs = itRWM->second.utime_abs; //uncorrected
      m_rwm_itime_abs = itRWM->second.itime_abs; //raw (before phase correction)
      m_rwm_time_abs  = itRWM->second.time_abs;  //phase-corrected
      m_rwm_time      = itRWM->second.time;
      m_rwm_phase_k   = itRWM->second.phase_k;
      m_rwm_resid     = itRWM->second.resid;
      if (fSaveWaveforms)
      {
        m_rwm_nsize = itRWM->second.wf.size();
        m_rwm_wf    = itRWM->second.wf;
      }
    } else {
      m_rwm_channel = 0;
      m_rwm_wfstart   = sbn::timing::NoTime;
      m_rwm_sample    = sbn::timing::NoTime;
      m_rwm_utime_abs = sbn::timing::NoTime; 
      m_rwm_itime_abs = sbn::timing::NoTime; 
      m_rwm_time_abs  = sbn::timing::NoTime;
      m_rwm_time      = sbn::timing::NoTime;
      m_rwm_phase_k   = kUnknownPhase;
      m_rwm_resid     = sbn::timing::NoTime;
    }

    if (itEW != EWSignals.end()) 
    {
      m_ew_channel   = itEW->second.channel;
      m_ew_wfstart   = itEW->second.wfstart;
      m_ew_sample    = itEW->second.sample;
      m_ew_utime_abs = itEW->second.utime_abs; //uncorrected
      m_ew_itime_abs = itEW->second.itime_abs; //raw (before phase correction)
      m_ew_time_abs  = itEW->second.time_abs;  //phase-corrected
      m_ew_time      = itEW->second.time;
      m_ew_phase_k   = itEW->second.phase_k;
      m_ew_resid     = itEW->second.resid;
      if (fSaveWaveforms)
      {
        m_ew_nsize = itEW->second.wf.size();
        m_ew_wf    = itEW->second.wf;
      }
    } else {
      m_ew_channel = 0;
      m_ew_wfstart   = sbn::timing::NoTime;
      m_ew_sample    = sbn::timing::NoTime;
      m_ew_utime_abs = sbn::timing::NoTime; 
      m_ew_itime_abs = sbn::timing::NoTime; 
      m_ew_time_abs  = sbn::timing::NoTime;
      m_ew_time      = sbn::timing::NoTime;
      m_ew_phase_k   = kUnknownPhase;
      m_ew_resid     = sbn::timing::NoTime;
    }
    
    fOutTree->Fill();
  }
}

DEFINE_ART_MODULE(icarus::timing::PMTBeamSignalsExtractor)

