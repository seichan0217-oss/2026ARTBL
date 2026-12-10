#include "Analysis.h"
#include "RawInput.h"

#include <TTree.h>

#include <algorithm>

namespace {
constexpr std::uint64_t timeFrame = 0x004d5246454d4954; // TIMEFRM
constexpr std::uint64_t subTimeFrame = 0x00454d4954425553; // SUBTIME
constexpr std::uint64_t heartbeatFrame = 0x0054414542545248; // HRTBEAT
constexpr std::uint32_t hrType = 5;
constexpr std::uint32_t lrType = 6;

bool timingWord(unsigned type)
{
    switch (type) {
    case 0x0b: case 0x0d: // TDC leading and trailing
    case 0x19: case 0x11: case 0x1a: case 0x12: // Throttling markers with TDC fields
        return true;
    default:
        return false;
    }
}

struct Frame {
    UInt_t time_frame_id = 0, fem_id = 0, fem_type = 0, hbf = 0;
    UInt_t hbd_flags = 0, time_offset = 0, hbd2_user_reg = 0;
    UInt_t generated_size = 0, transferred_size = 0;
    ULong64_t file_offset = 0;
    Bool_t has_hbd1 = false, has_hbd2 = false;
    std::vector<UInt_t> channel, tdc, tot, word_type;
    std::vector<ULong64_t> other_words;

    void branches(TTree& tree)
    {
        tree.Branch("time_frame_id", &time_frame_id);
        tree.Branch("fem_id", &fem_id);
        tree.Branch("fem_type", &fem_type);
        tree.Branch("hbf", &hbf);
        tree.Branch("hbd_flags", &hbd_flags);
        tree.Branch("time_offset", &time_offset);
        tree.Branch("has_hbd1", &has_hbd1);
        tree.Branch("has_hbd2", &has_hbd2);
        tree.Branch("hbd2_user_reg", &hbd2_user_reg);
        tree.Branch("generated_size", &generated_size);
        tree.Branch("transferred_size", &transferred_size);
        tree.Branch("file_offset", &file_offset);
        tree.Branch("channel", &channel);
        tree.Branch("tdc", &tdc);
        tree.Branch("tot", &tot);
        tree.Branch("word_type", &word_type);
        tree.Branch("other_words", &other_words);
    }
};

class Decoder {
public:
    Decoder(RawInput& input, Frame& frame, TTree& tree, std::uint32_t femid, unsigned channel)
        : input_(input), frame_(frame), tree_(tree), femid_(femid), channel_(channel) {}

    AmaneqResult run()
    {
        blocks(input_.size(), Scope::file);
        if (wrapped_ && !trailer_) input_.fail("missing FileSink trailer");
        if (!result_.minHbf) input_.fail("no HBD1 for the requested LR FEM ID");
        return std::move(result_);
    }

private:
    enum class Scope { file, time, subTime };

    void blocks(std::uint64_t end, Scope scope)
    {
        while (input_.position() < end) {
            const auto start = input_.position();
            unsigned char header[16];
            if (end - start < sizeof(header)) input_.fail("incomplete frame header");
            input_.read(header, sizeof(header));
            const auto tag = readLE64(header);
            const auto length = readLE32(header + 8);
            const auto headerLength = readLE32(header + 12) & 0xffff;
            if (headerLength < sizeof(header) || length < headerLength || length > end - start) {
                input_.fail("invalid frame length");
            }
            if (tag == subTimeFrame && scope != Scope::subTime) {
                unsigned char source[12];
                if (headerLength < sizeof(header) + sizeof(source)) input_.fail("short SUBTIME header");
                input_.read(source, sizeof(source));
                frame_.time_frame_id = readLE32(source);
                frame_.fem_type = readLE32(source + 4);
                frame_.fem_id = readLE32(source + 8);
                input_.skip(headerLength - sizeof(header) - sizeof(source));
                blocks(start + length, Scope::subTime);
            } else if (tag == timeFrame && scope == Scope::file) {
                input_.skip(headerLength - sizeof(header));
                blocks(start + length, Scope::time);
            } else if (tag == heartbeatFrame && scope == Scope::subTime) {
                input_.skip(headerLength - sizeof(header));
                frame_.file_offset = start;
                decodeFrame(length - headerLength);
            } else if (tag == fileSink && scope == Scope::file && start == 0) {
                wrapped_ = true;
                input_.skip(length - sizeof(header));
            } else if (tag == fileTrailer && scope == Scope::file && wrapped_ && start + length == end) {
                trailer_ = true;
                input_.skip(length - sizeof(header));
            } else {
                input_.fail("unexpected AMANEQ block type");
            }
        }
    }

    void decodeFrame(std::uint32_t size)
    {
        if (size % 8 != 0) input_.fail("HRTBEAT payload is not a sequence of 64-bit words");
        payload_.resize(size);
        input_.read(payload_.data(), size);

        frame_.has_hbd1 = frame_.has_hbd2 = false;
        frame_.hbf = frame_.hbd_flags = frame_.time_offset = 0;
        frame_.hbd2_user_reg = frame_.generated_size = frame_.transferred_size = 0;
        frame_.channel.clear();
        frame_.tdc.clear();
        frame_.tot.clear();
        frame_.word_type.clear();
        frame_.other_words.clear();

        const bool lr = frame_.fem_type == lrType;
        for (std::size_t i = 0; i < size; i += 8) {
            const auto word = readLE64(payload_.data() + i);
            const unsigned type = word >> 58;
            if (type == 0x1c) {
                if (frame_.has_hbd1) input_.fail("multiple HBD1 words in a heartbeat frame");
                frame_.has_hbd1 = true;
                frame_.hbf = word & 0xffffff;
                frame_.time_offset = (word >> 24) & 0xffff;
                frame_.hbd_flags = (word >> 40) & 0xffff;
            } else if (type == 0x1e) {
                if (frame_.has_hbd2) input_.fail("multiple HBD2 words in a heartbeat frame");
                frame_.has_hbd2 = true;
                frame_.hbd2_user_reg = (word >> 40) & 0xffff;
                frame_.generated_size = (word >> 20) & 0xfffff;
                frame_.transferred_size = word & 0xfffff;
            } else if ((lr || frame_.fem_type == hrType) && timingWord(type)) {
                frame_.channel.push_back(lr ? (word >> 50) & 0xff : (word >> 51) & 0x7f);
                frame_.tdc.push_back(lr ? (word >> 15) & 0x7ffff : word & 0x1fffffff);
                frame_.tot.push_back(lr ? (word >> 34) & 0xffff : (word >> 29) & 0x3fffff);
                frame_.word_type.push_back(type);
            } else {
                frame_.other_words.push_back(word);
            }
        }

        if (lr && (frame_.fem_id & 0xffff) == femid_) {
            if (!frame_.has_hbd1) input_.fail("missing HBD1 on requested LR board");
            result_.minHbf = std::min(result_.minHbf.value_or(frame_.hbf), frame_.hbf);
            for (std::size_t i = 0; i < frame_.tdc.size(); ++i) {
                if (frame_.channel[i] == channel_ &&
                    (frame_.word_type[i] == 0x0b || frame_.word_type[i] == 0x0d)) {
                    result_.times.push_back(frame_.hbf * hbfNs + frame_.tdc[i]);
                }
            }
        }
        if (tree_.Fill() < 0) input_.fail("failed to write AMANEQ tree entry");
        ++result_.frames;
    }

    RawInput& input_;
    Frame& frame_;
    TTree& tree_;
    std::uint32_t femid_;
    unsigned channel_;
    AmaneqResult result_;
    std::vector<unsigned char> payload_;
    bool wrapped_ = false;
    bool trailer_ = false;
};
} // namespace

AmaneqResult decodeAmaneq(const std::filesystem::path& raw, const std::filesystem::path& root,
                         std::uint32_t femid, unsigned channel)
{
    RawInput input(raw);
    TFile file(root.c_str(), "CREATE");
    checkRootFile(file);
    AmaneqResult result;
    {
        Frame frame;
        TTree tree("tree", "AMANEQ board heartbeat frames");
        frame.branches(tree);
        result = Decoder(input, frame, tree, femid, channel).run();
        if (tree.Write() <= 0) throw std::runtime_error("failed to write AMANEQ tree");
    }
    file.Close();
    checkRootFile(file);
    return result;
}
