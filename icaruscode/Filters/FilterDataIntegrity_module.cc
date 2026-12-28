////////////////////////////////////////////////////////////////////////
//
// FilterDataIntegrity class
//
////////////////////////////////////////////////////////////////////////

/// Framework includes
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Core/EDFilter.h"
#include "art/Framework/Principal/Event.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "artdaq-core/Data/Fragment.hh"

#include <set>
#include <string>
#include <vector>

///filters for events, etc
namespace filter
{

    class FilterDataIntegrity : public art::EDFilter
    {

    public:
        explicit FilterDataIntegrity(fhicl::ParameterSet const &);

        bool filter(art::Event &evt) override;

    private:

    // We will use this to keep track of the expected fragments in an event
    // but note we will assume the first event is complete to set this list
    std::set<int> fExpectedFragments;
    std::set<int>         fIgnoredFragments;  ///< Fragments to be ignored (e.g. Bottom CRT)
    std::set<std::string> fIgnoredContainers; ///< instance names of the fragment collections to ignore

    }; //class FilterDataIntegrity
}

///////////////////////////////////////////////////////

namespace {
    std::string idList(std::set<int> const& ids)
    {
        std::string s;
        for (int id: ids) s += (s.empty()? "": " ") + std::to_string(id);
        return s;
    }
}

filter::FilterDataIntegrity::FilterDataIntegrity(fhicl::ParameterSet const &pset)
    : EDFilter{pset}
{
    for (int id: pset.get<std::vector<int>>("IgnoredFragmentIDs", {})) fIgnoredFragments.insert(id);
    for (auto const& name: pset.get<std::vector<std::string>>("IgnoredContainers", {})) fIgnoredContainers.insert(name);
    if (!fIgnoredFragments.empty() || !fIgnoredContainers.empty())
        mf::LogInfo("FilterDataIntegrity") << "Ignoring fragment IDs: [" << idList(fIgnoredFragments)
            << "] and the fragments of " << fIgnoredContainers.size() << " collections";
}

bool filter::FilterDataIntegrity::filter(art::Event &event)
{
    bool filterPass = true;

	// get all the artdaq fragment collections in the event.
	std::vector<art::Handle<std::vector<artdaq::Fragment>>> fragmentHandles;
	fragmentHandles = event.getMany<std::vector<artdaq::Fragment>>();

    for (const auto& handle : fragmentHandles)
    {
        if (!fIgnoredContainers.count(handle.provenance()->productInstanceName())) continue;
        for (const auto& fragment : *handle) fIgnoredFragments.insert(fragment.fragmentID());
    }

    std::set<int> missingFragments(fExpectedFragments);
    std::set<int> emptyFragments;

    for (const auto& handle : fragmentHandles)
    {
        for (const auto& fragment : *handle)
        {
            int fragmentID = fragment.fragmentID();
            if (fIgnoredFragments.count(fragmentID)) continue;

            fExpectedFragments.insert(fragmentID);
            missingFragments.erase(fragmentID);

            std::string instanceName = handle.provenance()->productInstanceName();
            std::size_t found        = instanceName.find("Empty");

            if (found != std::string::npos) emptyFragments.insert(fragmentID);
        }
    }
    for (int id: fIgnoredFragments) { missingFragments.erase(id); fExpectedFragments.erase(id); }

    mf::LogDebug("FilterDataIntegrity") << "Expected fragments: " << fExpectedFragments.size() << " expected, has " << missingFragments.size() << " missing. There are " << emptyFragments.size() << " empty fragments";

    if (!missingFragments.empty() || !emptyFragments.empty())
    {
        mf::LogInfo("FilterDataIntegrity") << "Bad fragments: " << missingFragments.size() << ", " << emptyFragments.size()
            << " (missing IDs: [" << idList(missingFragments) << "], empty IDs: [" << idList(emptyFragments) << "])";

        filterPass = false;
    }

    return filterPass;
}

namespace filter
{

    DEFINE_ART_MODULE(FilterDataIntegrity)

} //namespace filt
