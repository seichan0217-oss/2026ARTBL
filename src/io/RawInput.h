#pragma once

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <system_error>

inline std::uint32_t readLE32(const unsigned char* p)
{
    return std::uint32_t(p[0]) | (std::uint32_t(p[1]) << 8) |
           (std::uint32_t(p[2]) << 16) | (std::uint32_t(p[3]) << 24);
}

inline std::uint64_t readLE64(const unsigned char* p)
{
    return readLE32(p) | (std::uint64_t(readLE32(p + 4)) << 32);
}

constexpr std::uint64_t fileSink = 0x004b4e53454c4946; // FILESNK
constexpr std::uint64_t fileTrailer = 0x004c5254454c4946; // FILETRL

class RawInputError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class RawInput {
public:
    explicit RawInput(const std::filesystem::path& path)
        : path_(path), stream_(path, std::ios::binary)
    {
        if (!stream_) fail("cannot open input");
        std::error_code error;
        size_ = std::filesystem::file_size(path, error);
        if (error) fail("cannot determine input size: " + error.message());
    }

    std::uint64_t position() const { return position_; }
    std::uint64_t size() const { return size_; }

    void read(unsigned char* data, std::size_t count)
    {
        if (count == 0) return;
        if (count > size_ - position_ ||
            !stream_.read(reinterpret_cast<char*>(data), std::streamsize(count))) {
            fail("truncated input");
        }
        position_ += count;
    }

    void skip(std::uint64_t count)
    {
        if (count == 0) return;
        if (count > size_ - position_ || !stream_.seekg(std::streamoff(count), std::ios::cur)) {
            fail("truncated input");
        }
        position_ += count;
    }

    [[noreturn]] void fail(const std::string& message) const
    {
        throw RawInputError(path_.string() + " at byte " + std::to_string(position_) + ": " + message);
    }

private:
    std::filesystem::path path_;
    std::ifstream stream_;
    std::uint64_t position_ = 0;
    std::uint64_t size_ = 0;
};
