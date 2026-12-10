#pragma once

#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>

class OutputDirectory {
public:
    explicit OutputDirectory(const std::filesystem::path& destination, bool overwrite = false)
        : destination_(std::filesystem::absolute(destination)), overwrite_(overwrite)
    {
        if (destination_.filename().empty()) destination_ = destination_.parent_path();
        checkDestination();
        const auto parent = destination_.parent_path();
        std::filesystem::create_directories(parent);
        auto pattern = (parent / ("." + destination_.filename().string() + ".XXXXXX")).string();
        if (!mkdtemp(pattern.data())) throw std::runtime_error("cannot create temporary output: " + pattern);
        temporary_ = pattern;
    }

    OutputDirectory(const OutputDirectory&) = delete;
    OutputDirectory& operator=(const OutputDirectory&) = delete;

    ~OutputDirectory()
    {
        if (!temporary_.empty()) {
            std::error_code error;
            std::filesystem::remove_all(temporary_, error);
        }
    }

    std::filesystem::path file(const std::string& name) const { return temporary_ / name; }

    void publish()
    {
        checkDestination();
        if (std::filesystem::exists(destination_)) {
            // Validate all targets before replacing any file. Keep unrelated results.
            for (const auto& file : std::filesystem::directory_iterator(temporary_)) {
                const auto target = destination_ / file.path().filename();
                const auto status = std::filesystem::symlink_status(target);
                if (std::filesystem::exists(status) && !std::filesystem::is_regular_file(status)) {
                    throw std::runtime_error("output target is not a regular file: " + target.string());
                }
            }
            for (const auto& file : std::filesystem::directory_iterator(temporary_)) {
                std::filesystem::rename(file.path(), destination_ / file.path().filename());
            }
            std::filesystem::remove(temporary_);
        } else {
            std::filesystem::rename(temporary_, destination_);
        }
        temporary_.clear();
    }

private:
    void checkDestination() const
    {
        const auto status = std::filesystem::symlink_status(destination_);
        if (!std::filesystem::exists(status)) return;
        if (!overwrite_) {
            throw std::runtime_error("output already exists: " + destination_.string());
        }
        if (!std::filesystem::is_directory(status)) {
            throw std::runtime_error("output is not a directory: " + destination_.string());
        }
    }

    std::filesystem::path destination_, temporary_;
    bool overwrite_;
};
