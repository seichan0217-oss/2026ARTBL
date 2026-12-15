#pragma once

#include "RootInput.h"
#include <TTreeReaderValue.h>
#include <cmath>
#include <vector>

// Preserve the complete matched record. No plane choice, hit choice or XY calibration.
struct JetTdcRecord {
    Long64_t eventNumber = -1;
    Bool_t overflow = false;
    std::vector<UInt_t> leadCh, lead, trailCh, trail;
    std::vector<Double_t> leadNs, trailNs;

    void branch(TTree& tree, const std::string& prefix)
    {
        tree.Branch((prefix + "_event_number").c_str(), &eventNumber, (prefix + "_event_number/L").c_str());
        tree.Branch((prefix + "_overflow").c_str(), &overflow, (prefix + "_overflow/O").c_str());
        tree.Branch((prefix + "_tdc_lead_ch").c_str(), &leadCh);
        tree.Branch((prefix + "_tdc_lead").c_str(), &lead);
        tree.Branch((prefix + "_tdc_lead_ns").c_str(), &leadNs);
        tree.Branch((prefix + "_tdc_trail_ch").c_str(), &trailCh);
        tree.Branch((prefix + "_tdc_trail").c_str(), &trail);
        tree.Branch((prefix + "_tdc_trail_ns").c_str(), &trailNs);
    }
};

class JetTdcRecordReader {
public:
    JetTdcRecordReader(const std::filesystem::path& path, double tickNs)
        : input_(path, {"event_number", "overflow", "tdc_lead_ch", "tdc_lead", "tdc_trail_ch", "tdc_trail"}),
          reader_(input_.tree()), event_(reader_, "event_number"), overflow_(reader_, "overflow"),
          leadCh_(reader_, "tdc_lead_ch"), lead_(reader_, "tdc_lead"),
          trailCh_(reader_, "tdc_trail_ch"), trail_(reader_, "tdc_trail"), tickNs_(tickNs)
    {
        if (!std::isfinite(tickNs_) || tickNs_ <= 0) input_.fail("invalid internal TDC tick");
    }

    JetTdcRecord read(Long64_t entry)
    {
        if (reader_.SetEntry(entry) != TTreeReader::kEntryValid)
            input_.fail("cannot read matched Jet record " + std::to_string(entry));
        JetTdcRecord result;
        result.eventNumber = *event_;
        result.overflow = *overflow_;
        result.leadCh = *leadCh_; result.lead = *lead_;
        result.trailCh = *trailCh_; result.trail = *trail_;
        convert(result.leadCh, result.lead, result.leadNs);
        convert(result.trailCh, result.trail, result.trailNs);
        return result;
    }

private:
    void convert(const std::vector<UInt_t>& channels, const std::vector<UInt_t>& counts,
                 std::vector<Double_t>& ns) const
    {
        if (channels.size() != counts.size()) input_.fail("inconsistent internal TDC vectors");
        ns.reserve(counts.size());
        for (std::size_t i = 0; i < counts.size(); ++i) {
            if (channels[i] >= 128 || counts[i] >= 32768) input_.fail("invalid decoded internal TDC hit");
            ns.push_back(counts[i] * tickNs_);
        }
    }
    RootInput input_;
    TTreeReader reader_;
    TTreeReaderValue<UInt_t> event_;
    TTreeReaderValue<Bool_t> overflow_;
    TTreeReaderValue<std::vector<UInt_t>> leadCh_, lead_, trailCh_, trail_;
    double tickNs_;
};
