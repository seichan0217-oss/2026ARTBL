#include <cstring>
#include <endian.h>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "TFile.h"
#include "TString.h"
#include "TTree.h"

#include "FileSinkHeader.h"
#include "FileSinkTrailer.h"
#include "RayRawData.h"

using namespace std;

static_assert(sizeof(FileSinkHeader::v1::Header) == 304, "FileSinkHeader size");
static_assert(sizeof(FileSinkTrailer::v1::Trailer) == 304, "FileSinkTrailer size");

constexpr uint32_t kNoStamp = 0xffffffff;

bool read_u32_le(istream& is, uint32_t& out) {
  unsigned char b[4];
  if (!is.read(reinterpret_cast<char*>(b), 4)) return false;
  out = (uint32_t)b[0]
     | ((uint32_t)b[1] << 8)
     | ((uint32_t)b[2] << 16)
     | ((uint32_t)b[3] << 24);
  return true;
}

void ReadExact(istream* ifs, void* dst, size_t n) {
  if (!ifs->read(reinterpret_cast<char*>(dst), (streamsize)n))
    throw runtime_error("EOF/IO error");
}

void PrintTime(const char* label, time_t t) {
  tm tm = *localtime(&t);
  cout << label << put_time(&tm, "%Y-%m-%d %H:%M:%S %Z") << endl;
}

int main(int argc, char* argv[]) {
  namespace RR = RayRaw::Data;
  if (argc != 3) {
    cerr << "./bin [input.dat] [output.root]" << endl;
    return -1;
  }
  auto in_name  = TString(argv[1]);
  auto out_name = TString(argv[2]);

  ifstream ifs(in_name, ios::binary);
  if (!ifs) {
    cerr << "failed to open " << in_name << endl;
    return -1;
  }

  // FileSink header (RayRawSampler -> FileSink). Files written by daq.exe have none.
  bool has_fs_header = false;
  FileSinkHeader::v1::Header h_fsh{};
  uint64_t magic = 0;
  if (ifs.read(reinterpret_cast<char*>(&magic), 8) && magic == FileSinkHeader::v1::MAGIC) {
    ReadExact(&ifs, reinterpret_cast<char*>(&h_fsh) + sizeof(uint64_t), sizeof(FileSinkHeader::v1::Header) - sizeof(uint64_t));
    has_fs_header = true;
    cout << "FairMQ device type: " << h_fsh.fairMQDeviceType << endl;
    cout << "Run number: "         << h_fsh.runNumber        << endl;
    PrintTime("Start: ", h_fsh.startUnixtime);
  } else {
    ifs.clear();
    ifs.seekg(0);
    cout << "No FileSink header: reading the file as a raw RAYRAW stream (daq.exe format)" << endl;
  }

  auto out_file = TFile(out_name, "recreate");
  auto out_tree = TTree("tree", "tree");
  uint32_t magic_word;
  uint32_t event_number;
  uint32_t trigger_tag;
  uint32_t en_rm;
  uint32_t overflow;
  uint32_t n_words;
  bool     has_stamp;
  uint32_t stamp;
  uint32_t stamp_hbf;
  uint32_t stamp_count;
  vector<uint16_t> adc_ch;
  vector<uint16_t> adc_coarse;
  vector<uint16_t> adc;
  vector<uint16_t> tdc_lead_ch;
  vector<uint16_t> tdc_lead;
  vector<uint16_t> tdc_trail_ch;
  vector<uint16_t> tdc_trail;
  out_tree.Branch("magic",        &magic_word,   "magic/i");
  out_tree.Branch("event_number", &event_number, "event_number/i");
  out_tree.Branch("trigger_tag",  &trigger_tag,  "trigger_tag/i");
  out_tree.Branch("en_rm",        &en_rm,        "en_rm/i");
  out_tree.Branch("overflow",     &overflow,     "overflow/i");
  out_tree.Branch("n_words",      &n_words,      "n_words/i");
  out_tree.Branch("has_stamp",    &has_stamp,    "has_stamp/O");
  out_tree.Branch("stamp",        &stamp,        "stamp/i");
  out_tree.Branch("stamp_hbf",    &stamp_hbf,    "stamp_hbf/i");
  out_tree.Branch("stamp_count",  &stamp_count,  "stamp_count/i");
  out_tree.Branch("adc_ch",       &adc_ch);
  out_tree.Branch("adc_coarse",   &adc_coarse);
  out_tree.Branch("adc",          &adc);
  out_tree.Branch("tdc_lead_ch",  &tdc_lead_ch);
  out_tree.Branch("tdc_lead",     &tdc_lead);
  out_tree.Branch("tdc_trail_ch", &tdc_trail_ch);
  out_tree.Branch("tdc_trail",    &tdc_trail);

  uint64_t n_events    = 0;
  uint64_t n_overflow  = 0;
  uint64_t n_stamp     = 0;
  uint64_t n_jumps     = 0;
  uint64_t n_unknown   = 0;
  uint32_t first_event = 0;
  uint32_t prev_event  = 0;
  bool has_trailer = false;
  int status = 0;
  vector<uint32_t> body;
  RR::Header2 h2{};
  RR::Header3 h3{};
  RR::Bits    bits{};
  uint32_t w0;
  while (read_u32_le(ifs, w0)) {
    if ((w0 & RR::kEigenWordMask) != RR::kEigenWordHigh) {
      uint32_t w1 = 0;
      if (has_fs_header && w0 == (uint32_t)FileSinkTrailer::v1::MAGIC
          && read_u32_le(ifs, w1) && w1 == (uint32_t)(FileSinkTrailer::v1::MAGIC >> 32)) {
        FileSinkTrailer::v1::Trailer h_fst{};
        try {
          ReadExact(&ifs, reinterpret_cast<char*>(&h_fst) + sizeof(uint64_t),
                    sizeof(FileSinkTrailer::v1::Trailer) - sizeof(uint64_t));
        } catch (const exception&) {
          cerr << "Truncated FileSink trailer" << endl;
          status = -1;
          break;
        }
        has_trailer = true;
        PrintTime("Stop: ", h_fst.stopUnixtime);
        break;
      }
      cerr << "Invalid header word: 0x" << hex << w0 << dec << " after " << n_events << " events" << endl;
      status = -1;
      break;
    }
    if (!read_u32_le(ifs, h2.raw) || !read_u32_le(ifs, h3.raw)) {
      cerr << "Truncated event header after " << n_events << " events" << endl;
      status = -1;
      break;
    }
    if (h2.fixed != RR::kHeader2Fixed || h2.zero != 0 || h3.fixed != RR::kHeader3Fixed || h3.zero != 0) {
      cerr << "Invalid event header: 0x" << hex << w0 << " 0x" << h2.raw << " 0x" << h3.raw << dec
           << " after " << n_events << " events" << endl;
      status = -1;
      break;
    }
    body.resize(h2.size);
    if (!ifs.read(reinterpret_cast<char*>(body.data()), (streamsize)(sizeof(uint32_t) * body.size()))) {
      cerr << "Truncated event body (event number " << h3.event << ", " << h2.size << " words)" << endl;
      status = -1;
      break;
    }

    magic_word   = w0;
    event_number = h3.event;
    trigger_tag  = h3.tag;
    en_rm        = h3.en_rm;
    overflow     = h2.overflow;
    n_words      = h2.size;
    has_stamp    = false;
    stamp        = kNoStamp;
    stamp_hbf    = kNoStamp;
    stamp_count  = kNoStamp;
    adc_ch.clear();
    adc_coarse.clear();
    adc.clear();
    tdc_lead_ch.clear();
    tdc_lead.clear();
    tdc_trail_ch.clear();
    tdc_trail.clear();
    for (auto w : body) {
      bits.raw = le32toh(w);
      if (bits.tdc_magic == RR::kMagicTdcLeading) {
        tdc_lead_ch.push_back(bits.tdc_ch);
        tdc_lead.push_back(bits.tdc);
      } else if (bits.tdc_magic == RR::kMagicTdcTrailing) {
        tdc_trail_ch.push_back(bits.tdc_ch);
        tdc_trail.push_back(bits.tdc);
      } else if (bits.adc_magic == RR::kMagicAdc) {
        adc_ch.push_back(bits.adc_ch);
        adc_coarse.push_back(bits.adc_coarse);
        adc.push_back(bits.adc);
      } else if (bits.ts_magic == RR::kMagicTimeStamp) {
        if (has_stamp) {
          cerr << "More than one time stamp word in event number " << h3.event << endl;
        }
        has_stamp   = true;
        stamp       = bits.raw & 0xffffff;
        stamp_hbf   = bits.ts_hbf;
        stamp_count = bits.ts_count;
      } else {
        if (n_unknown < 10) {
          cerr << "Unknown data word: 0x" << hex << bits.raw << dec << " in event number " << h3.event << endl;
        }
        ++n_unknown;
      }
    }
    out_tree.Fill();

    if (n_events == 0) {
      first_event = h3.event;
    } else if (h3.event != ((prev_event + 1) & 0xffff)) {
      ++n_jumps;
    }
    prev_event = h3.event;
    ++n_events;
    n_overflow += h2.overflow;
    n_stamp    += has_stamp;
  }

  if (has_trailer) {
    char extra;
    if (ifs.read(&extra, 1)) {
      cerr << "Data after the FileSink trailer" << endl;
      status = -1;
    }
  } else if (has_fs_header && status == 0) {
    cerr << "No FileSink trailer" << endl;
    status = -1;
  }

  cout << "Events: " << n_events;
  if (n_events > 0) {
    cout << " (event number " << first_event << " .. " << prev_event << ", jumps " << n_jumps << ")";
  }
  cout << endl;
  cout << "Overflow events: "          << n_overflow << endl;
  cout << "Events with a time stamp: " << n_stamp    << endl;
  cout << "Unknown data words: "       << n_unknown  << endl;

  out_file.Write();
  return status;
}
