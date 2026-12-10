#include "Analysis.h"
#include "RawInput.h"

#include <TH2F.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <numeric>

namespace {
constexpr std::uint32_t eventHeaderV1 = 0xffff0160;
constexpr std::uint32_t eventHeaderV2 = 0xffff0162;

struct Event {
    UInt_t magic = 0, event_number = 0, trigger_tag = 0, n_words = 0;
    UInt_t stamp = 0, stamp_hbf = 0, stamp_count = 0;
    Bool_t has_stamp = false, overflow = false, en_rm = false;
    ULong64_t file_offset = 0;
    std::vector<UInt_t> adc_ch, adc_coarse, adc;
    std::vector<UInt_t> tdc_lead_ch, tdc_lead, tdc_trail_ch, tdc_trail;
    std::vector<UInt_t> other_words, pulse_ch, pulse_start, pulse_peak_coarse;
    std::vector<Float_t> pulse_peak, pulse_integral;
    std::array<Float_t, 32> baseline{};

    void branches(TTree& tree)
    {
        tree.Branch("magic", &magic);
        tree.Branch("event_number", &event_number);
        tree.Branch("trigger_tag", &trigger_tag);
        tree.Branch("en_rm", &en_rm);
        tree.Branch("overflow", &overflow);
        tree.Branch("n_words", &n_words);
        tree.Branch("file_offset", &file_offset);
        tree.Branch("has_stamp", &has_stamp);
        tree.Branch("stamp", &stamp);
        tree.Branch("stamp_hbf", &stamp_hbf);
        tree.Branch("stamp_count", &stamp_count);
        tree.Branch("adc_ch", &adc_ch);
        tree.Branch("adc_coarse", &adc_coarse);
        tree.Branch("adc", &adc);
        tree.Branch("tdc_lead_ch", &tdc_lead_ch);
        tree.Branch("tdc_lead", &tdc_lead);
        tree.Branch("tdc_trail_ch", &tdc_trail_ch);
        tree.Branch("tdc_trail", &tdc_trail);
        tree.Branch("other_words", &other_words);
        tree.Branch("baseline", baseline.data(), "baseline[32]/F");
        tree.Branch("pulse_ch", &pulse_ch);
        tree.Branch("pulse_start", &pulse_start);
        tree.Branch("pulse_peak_coarse", &pulse_peak_coarse);
        tree.Branch("pulse_peak", &pulse_peak);
        tree.Branch("pulse_integral", &pulse_integral);
    }

    void clearPayload()
    {
        has_stamp = false;
        stamp = stamp_hbf = stamp_count = 0;
        adc_ch.clear();
        adc_coarse.clear();
        adc.clear();
        tdc_lead_ch.clear();
        tdc_lead.clear();
        tdc_trail_ch.clear();
        tdc_trail.clear();
        other_words.clear();
        baseline.fill(-1);
        pulse_ch.clear();
        pulse_start.clear();
        pulse_peak_coarse.clear();
        pulse_peak.clear();
        pulse_integral.clear();
    }
};

class Waveforms {
public:
    Waveforms()
    {
        baseline_.SetDirectory(nullptr);
        peak_.SetDirectory(nullptr);
        integral_.SetDirectory(nullptr);
    }

    void clear()
    {
        for (auto& channel : channels_) channel.clear();
    }

    void add(unsigned channel, unsigned coarse, unsigned value)
    {
        channels_[channel].push_back({coarse, value});
    }

    void analyze(Event& event)
    {
        for (unsigned ch = 0; ch < channels_.size(); ++ch) {
            const auto& samples = channels_[ch];
            const auto n = std::min<std::size_t>(10, samples.size());
            if (n == 0) continue;
            const auto sum = std::accumulate(samples.begin(), samples.begin() + n, 0u,
                [](unsigned total, const Sample& sample) { return total + sample.value; });
            const float baseline = static_cast<float>(sum) / n;
            event.baseline[ch] = baseline;
            baseline_.Fill(ch, baseline);

            std::size_t i = n;
            while (i < samples.size()) {
                if (baseline - samples[i].value < 50) {
                    ++i;
                    continue;
                }
                const auto start = i;
                auto peak = i;
                float integral = 0;
                while (i < samples.size() && baseline - samples[i].value >= 10) {
                    if (samples[i].value < samples[peak].value) peak = i;
                    integral += baseline - samples[i].value;
                    ++i;
                }
                const float amplitude = baseline - samples[peak].value;
                event.pulse_ch.push_back(ch);
                event.pulse_start.push_back(samples[start].coarse);
                event.pulse_peak_coarse.push_back(samples[peak].coarse);
                event.pulse_peak.push_back(amplitude);
                event.pulse_integral.push_back(integral);
                peak_.Fill(ch, amplitude);
                integral_.Fill(ch, integral);
            }
        }
    }

    void write(const std::filesystem::path& hist)
    {
        TFile file(hist.c_str(), "CREATE");
        checkRootFile(file);
        if (baseline_.Write() <= 0 || peak_.Write() <= 0 || integral_.Write() <= 0) {
            throw std::runtime_error("failed to write RAYRAW histograms");
        }
        file.Close();
        checkRootFile(file);
    }

private:
    struct Sample { unsigned coarse; unsigned value; };
    std::array<std::vector<Sample>, 32> channels_;
    TH2F baseline_{"adc_baseline", "ADC baseline;Channel;ADC count", 32, 0, 32, 256, 0, 1024};
    TH2F peak_{"pulse_peak", "Pulse peak;Channel;ADC count", 32, 0, 32, 256, 0, 1024};
    TH2F integral_{"pulse_integral", "Pulse integral;Channel;ADC count #times sample", 32, 0, 32, 400, 0, 40000};
};

RayrawResult readEvents(RawInput& input, TTree& tree, Event& event, Waveforms& waveforms)
{
    RayrawResult result;
    bool wrapped = false;
    bool trailer = false;
    std::vector<unsigned char> body;
    while (input.position() < input.size()) {
        event.file_offset = input.position();
        unsigned char header[12];
        input.read(header, 8);
        const auto tag = readLE64(header);
        if (tag == fileSink || tag == fileTrailer) {
            input.read(header + 8, 4);
            const auto count = readLE32(header + 8);
            if (count < 16) input.fail("invalid FileSink record length");
            input.skip(count - 12);
            if (tag == fileSink && event.file_offset == 0) {
                wrapped = true;
            } else if (tag == fileTrailer && wrapped && input.position() == input.size()) {
                trailer = true;
            } else {
                input.fail("unexpected FileSink header or trailer");
            }
            continue;
        }

        event.magic = readLE32(header);
        if (event.magic != eventHeaderV1 && event.magic != eventHeaderV2) {
            input.fail("unexpected RAYRAW event header");
        }
        input.read(header + 8, 4);
        const auto h2 = readLE32(header + 4);
        const auto h3 = readLE32(header + 8);
        if ((h2 & 0xfff80000) != 0xff000000 || (h3 & 0xff700000) != 0xff000000) {
            input.fail("invalid RAYRAW event header fields");
        }
        event.n_words = h2 & 0x3ffff;
        event.overflow = (h2 >> 18) & 1;
        event.event_number = h3 & 0xffff;
        event.trigger_tag = (h3 >> 16) & 0xf;
        event.en_rm = (h3 >> 23) & 1;

        body.resize(event.n_words * 4);
        input.read(body.data(), body.size());
        event.clearPayload();
        waveforms.clear();
        for (std::size_t i = 0; i < body.size(); i += 4) {
            const auto word = readLE32(body.data() + i);
            const auto type = word >> 24;
            if (type == 0xcc) {
                event.tdc_lead_ch.push_back((word >> 16) & 0x7f);
                event.tdc_lead.push_back(word & 0x7fff);
            } else if (type == 0xcd) {
                event.tdc_trail_ch.push_back((word >> 16) & 0x7f);
                event.tdc_trail.push_back(word & 0x7fff);
            } else if (type == 0xf3) {
                if (event.has_stamp) input.fail("multiple timestamps in a RAYRAW event");
                event.has_stamp = true;
                event.stamp = word & 0xffffff;
                event.stamp_hbf = event.stamp >> 9;
                event.stamp_count = event.stamp & 0x1ff;
            } else if ((word >> 28) == 0xa) {
                const unsigned ch = (word >> 23) & 0x1f;
                const unsigned coarse = (word >> 10) & 0x7ff;
                const unsigned adc = word & 0x3ff;
                event.adc_ch.push_back(ch);
                event.adc_coarse.push_back(coarse);
                event.adc.push_back(adc);
                waveforms.add(ch, coarse, adc);
            } else {
                event.other_words.push_back(word);
            }
        }
        if (event.has_stamp) result.times.push_back(event.stamp * rayrawTickNs);
        waveforms.analyze(event);
        if (tree.Fill() < 0) throw std::runtime_error("failed to write RAYRAW tree entry");
        ++result.events;
    }
    if (wrapped && !trailer) input.fail("missing FileSink trailer");
    if (result.events == 0) input.fail("no RAYRAW events");
    return result;
}
} // namespace

RayrawResult decodeRayraw(const std::filesystem::path& raw, const std::filesystem::path& root,
                         const std::filesystem::path& hist)
{
    RawInput input(raw);
    Waveforms waveforms;
    TFile file(root.c_str(), "CREATE");
    checkRootFile(file);
    RayrawResult result;
    {
        Event event;
        TTree tree("tree", "RAYRAW events and waveform pulses");
        event.branches(tree);
        result = readEvents(input, tree, event, waveforms);
        if (tree.Write() <= 0) throw std::runtime_error("failed to write RAYRAW tree");
    }
    file.Close();
    checkRootFile(file);
    waveforms.write(hist);
    return result;
}
