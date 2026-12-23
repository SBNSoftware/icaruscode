/**
 * @file   icaruscode/Decode/ChannelMapping/ChannelMapSQLite.h
 * @author T. Usher (factorised by Gianluca Petrillo, petrillo@slac.stanford.edu)
 * @see    icaruscode/Decode/ChannelMapping/ChannelMapSQLite.cxx
 */

#ifndef ICARUSCODE_DECODE_CHANNELMAPPING_CHANNELMAPSQLITE_H
#define ICARUSCODE_DECODE_CHANNELMAPPING_CHANNELMAPSQLITE_H

// ICARUS libraries
#include "icaruscode/Decode/ChannelMapping/RunPeriods.h"
#include "icaruscode/Decode/ChannelMapping/IChannelMapping.h"
#include "icarusalg/Utilities/mfLoggingClass.h"

// framework libraries
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/Atom.h"

// C++ standard libraries
#include <memory>
#include <set>
#include <string>


namespace icarusDB { class ChannelMapSQLite; };

/**
 * @brief Interface with ICARUS channel mapping SQLite database.
 * 
 * This interface fills "standard" data structures from a SQLite database.
 * These data structures are then managed by a ICARUS service provider
 * (`icarusDB::IICARUSChannelMap`).
 * 
 */
namespace lariov { class DBFolder; }

class icarusDB::ChannelMapSQLite
  : public IChannelMapping, private icarus::ns::util::mfLoggingClass
{
  /// Tells `fhicl::Table` to ignore the parameter for _art_ tool configuration.
  struct IgnoreArtToolConfig
    { std::set<std::string> operator()() { return { "tool_type" }; } };
  
    public:
  
  struct Config {
    using Name = fhicl::Name;
    using Comment = fhicl::Comment;
    
    fhicl::Atom<std::string> DBFileName {
      Name{ "DBFileName" },
      Comment{ "name of the channel mapping database SQLite file" }
      };
    
    fhicl::Atom<std::string> CalibDBFileName {
      Name{ "CalibDBFileName" },
      Comment{ "name of the CRT calibration database SQLite file" }
      };
    
    fhicl::Atom<std::string> Tag {
      Name{ "Tag" },
      Comment{ "tag/version of the database to load" }
      };
    
    fhicl::Atom<std::string> TimingDBFileName {
      Name{ "TimingDBFileName" },
      Comment{ "name of the CRT timing database SQLite file (empty: not used)" },
      ""
      };
    
    fhicl::Atom<std::string> TimingTag {
      Name{ "TimingTag" },
      Comment{ "tag/version of the CRT timing database" },
      ""
      };
    
    fhicl::Atom<int> CRTCalibrationRun {
      Name{ "CRTCalibrationRun" },
      Comment{
        "run selecting the CRT calibration in the database (0: run from the file;"
        " runs before the first interval of validity use the last one)"
        },
      0 // default
      };
    
    fhicl::Atom<std::string> LogCategory {
      Name{ "LogCategory" },
      Comment{ "name of the streams to send console messages to" },
      "ChannelMapSQLite" // default
      };
    
  }; // Config
  
  
  /// Constructor: configures the object.
  explicit ChannelMapSQLite(Config const& config);
  
  
  /**
   * @brief   Prepares the object for queries pertaining the specified period.
   * @param   period the period to be prepared for
   * @return  whether values cached from the previous period are invalidated
   * 
   * Periods are defined in `icarusDB::RunPeriods` class.
   * 
   * If the return value is `true`, caller should follow by rebuilding all the
   * maps they need to use.
   * If the return value is `false`, all maps built after the previous call to
   * `SelectPeriod()` are still current for `period`: building new ones is not
   * necessary, but it's not harmful either (at most, wasteful).
   */
  virtual bool SelectPeriod(RunPeriod period) override;
  
  /**
   * @brief   Selects the run for the CRT calibration database.
   * @param   run the run being processed
   * @return  whether the CRT calibration must be read again
   * 
   * The CRT calibration (`BuildSideCRTCalibrationMap()`,
   * `BuildTopCRTLightYieldMap()`) is read from the interval of validity of
   * `run` (database begin time `1'000'000'000 + run`, as the other ICARUS
   * calibration databases), unless a run is forced by the `CRTCalibrationRun`
   * configuration parameter. Runs before the first interval of the tag use
   * the last interval of the tag, with a warning.
   */
  virtual bool SelectCRTCalibrationRun(int run) override;
  
  
  /// Fill mapping between TPC Fragment IDs and the related crate and readout
  /// information.
  virtual int BuildTPCFragmentIDToReadoutIDMap
    (TPCFragmentIDToReadoutIDMap&) const override;
  
  /// Fill mapping between TPC readout boards and the channel information.
  virtual int BuildTPCReadoutBoardToChannelMap
    (TPCReadoutBoardToChannelMap&) const override;
  
  /// Fill mapping between PMT fragment IDs and the related crate and readout
  /// information.
  virtual int BuildPMTFragmentToDigitizerChannelMap
    (PMTFragmentToDigitizerChannelMap&) const override;
  
  
  /// Fill mapping between side CRT hardware mac_address and the simulated
  /// mac_address.
  virtual int BuildCRTChannelIDToHWtoSimMacAddressPairMap
    (CRTChannelIDToHWtoSimMacAddressPairMap&) const override;
  
  /// Fill mapping between top CRT channel ID and the simulated mac_address.
  virtual int BuildTopCRTHWtoSimMacAddressPairMap(TopCRTHWtoSimMacAddressPairMap&) const
    override;
  
  /// Fill CRT calibration information.
  virtual int BuildSideCRTCalibrationMap(SideCRTChannelToCalibrationMap&) const
    override;
  
  /// Fill Top CRT light yields (column `lightyield` of the CRT calibration
  /// database, PE/MeV; the map is left empty if the column is not present).
  virtual int BuildTopCRTLightYieldMap(TopCRTChannelToLightYieldMap&) const
    override;
  
  /// Fill CRT FEB timing (CRT timing database, same run as the CRT calibration).
  virtual int BuildCRTFEBTimingMap(CRTFEBTimingMap&) const override;
  
  
    private:

  /// Record of all relevant table names.
  struct TableNames_t {
    std::string TPCfragmentMap;
    std::string TPCreadoutBoardMap;
    std::string PMTfragmentMap;
    std::string CRTsideMap;
    std::string CRTtopMap;
    // NOTE: CRT side calibration is is a different type of database which uses a (currently hard-coded) timestamp
  };
  
  /// SQLite callback function: SQLite will call this including `argc` arguments
  /// each from a column named from `colNames` with the value in `argv`.
  using SQLiteCallbackFunc_t
    = int(*)(void* data, int argc, char** argv, char** colNames);


  // --- BEGIN --- Configuration parameters ------------------------------------
  
  std::string const fDBFileName;      ///< File name of our SQLite database.
  std::string const fCalibDBFileName; ///< File name of our side CRT calibration SQLite database.
  std::string const fTag;             ///< Tag for conditioned database.
  std::string const fTimingDBFileName; ///< File name of the CRT timing SQLite database (empty: none).
  std::string const fTimingTag;       ///< Tag of the CRT timing database.
  int const fCRTCalibrationRunConfig; ///< Run forced for the CRT calibration (0: none).
  
  std::string const fLogCategory;     ///< Message facility category name.
  
  // --- END ----- Configuration parameters ------------------------------------

  /// The set of tables being served. Chosen by `SelectRun()`.
  TableNames_t const* fCurrentTable = nullptr;
  
  /// Run of the CRT calibration (0: none selected yet, last interval of the tag).
  int fCRTCalibrationRun = 0;
  
  /// Whether the fallback to the last interval of the tag was already reported.
  mutable bool fCRTCalibrationFallbackReported = false;
  
  /// Opens the CRT calibration database at the interval of `fCRTCalibrationRun`.
  std::unique_ptr<lariov::DBFolder> openCRTCalibration() const;
  
  /// Whether the fallback to the last interval of the CRT timing tag was already reported.
  mutable bool fCRTTimingFallbackReported = false;
  
  /// Opens a CRT database folder at the interval of `fCRTCalibrationRun`.
  std::unique_ptr<lariov::DBFolder> openCRTFolder
    (std::string const& folder, std::string const& tag, bool& fallbackReported) const;

  /**
   * @brief Reads a full `table` from the database and process data with `func`.
   * @param table name of the table to read
   * @param func callback function to be called to process the fetched data
   * @param data pointer to a memory data region
   * @return an error code, `SQLITE_OK` on success
   * 
   * The full content of the table named `table` is read from the configured
   * database. A connection to the database is opened, used and finally closed.
   * 
   * The callback function `func` is executed with the newly loaded data.
   * The pointer `data` is passed to that function, which can reinterpret it
   * and modify it in the usual untyped C-style data transfer.
   */
  int GetDataset
    (std::string const& table, SQLiteCallbackFunc_t func, void* data) const;
  
  
  /// The list of names of tables.
  static std::array<TableNames_t, RunPeriods::NPeriods> const TableNameSets;
  
  
  // --- BEGIN --- SQLite callback functions -----------------------------------
  /**
   * @name SQLite callback functions
   * 
   * These (static) functions are executed during SQLite calls (in
   * `GetDataset()`) to translate the data from a table into something we can
   * use.
   * They all adhere to the prototype `SQLiteCallbackFunc_t`, with:
   * 
   * @param[out] dataOut a pointer to a data area; this pointer can be casted
   *                     to the actual data type and then filled
   * @param argc the number of columns in the table
   * @param argv the values on columns in one database row (`argc` in count)
   * @param azColName the names of the columns (`argc` in count)
   */
  /// @{
  
  /**
   * @brief Builds a map between the TPC Fragment IDs and the readout board IDs.
   * 
   * Here we expect there will be some number of boards per Fragment.
   */
  static int buildTPCFragmentIDToReadoutIDMap_callback
    (void* dataOut, int argc, char**argv, char** azColName);
  
  /**
   * @brief Builds a map between the TPC readout board IDs and the associated
   *        channels.
   *
   * For each readout board ID we expect a number of channels back from the data
   * base. So the returned data structure will be a map of readout ID to a
   * vector of channels.
   */
  static int buildTPCReadoutBoardToChannelMap_callback
    (void* dataOut, int argc, char**argv, char** azColName);
  
  /// Fills the PMT fragment map with the information from one channel.
  static int buildPMTFragmentToDigitizerChannelMap_callback
    (void* dataOut, int argc, char**argv, char** azColName);
  
  /// Fills the channel mapping for side CRT.
  static int buildCRTChannelIDToHWtoSimMacAddressPairMap_callback
    (void* dataOut, int argc, char**argv, char** azColName);
  
  /// Fills the channel mapping for top CRT.
  static int buildTopCRTHWtoSimMacAddressPairMap_callback
    (void* dataOut, int argc, char**argv, char** azColName);
  
  /// @}
  // --- END ----- SQLite callback functions -----------------------------------
  
  
}; // icarusDB::ChannelMapSQLite


#endif // ICARUSCODE_DECODE_CHANNELMAPPING_CHANNELMAPSQLITE_H
