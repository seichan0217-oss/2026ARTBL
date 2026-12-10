#include <TFile.h>
#include <TH1D.h>

int main(int argc, char** argv)
{
    if (argc != 2) return 1;
    TFile file(argv[1], "RECREATE");
    if (file.IsZombie()) return 1;
    for (unsigned ch : {1u, 2u, 5u, 6u}) {
        const auto name = "pulse_height_all_ch" + std::to_string(ch);
        TH1D empty(name.c_str(), "", 1024, -0.5, 1023.5);
        if (empty.Write() <= 0) return 1;
    }
    file.Close();
    return file.TestBit(TFile::kWriteError) ? 1 : 0;
}
