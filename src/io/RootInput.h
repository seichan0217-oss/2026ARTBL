#pragma once

#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>

#include <filesystem>
#include <initializer_list>
#include <stdexcept>
#include <string>

class RootInput {
public:
    RootInput(const std::filesystem::path& path, std::initializer_list<const char*> branches, const char* treeName = "tree")
        : file_(path.c_str(), "READ")
    {
        if (file_.IsZombie()) fail("cannot open ROOT file");
        tree_ = file_.Get<TTree>(treeName);
        if (!tree_) fail(std::string("missing ") + treeName);
        for (const char* branch : branches) {
            if (!tree_->GetBranch(branch)) fail(std::string("missing branch ") + branch);
        }
    }

    TTree* tree() const { return tree_; }

    [[noreturn]] void fail(const std::string& message) const
    {
        throw std::runtime_error(file_.GetName() + std::string(": ") + message);
    }

    void checkEnd(TTreeReader& reader) const
    {
        if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) fail("unable to read tree");
    }

private:
    TFile file_;
    TTree* tree_ = nullptr;
};
