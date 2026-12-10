#pragma once
#include <array>
#include <utility>
namespace artbl {
inline constexpr std::array<const char*, 19> hrNames{
    "tof_1st_40mm_1", "tof_1st_40mm_2", "tof_1st_50mm_1", "tof_1st_50mm_2",
    "tof_2nd_50mm_1", "tof_2nd_50mm_2", "tof_1st_120mm_1", "tof_1st_120mm_2",
    "mcppmt", "qt_tof_1st_40mm_1", "qt_tof_1st_40mm_2", "qt_tof_1st_50mm_1",
    "qt_tof_1st_50mm_2", "qt_tof_2nd_50mm_1", "qt_tof_2nd_50mm_2", "qt_unused",
    "qt_tof_1st_120mm_1", "qt_tof_1st_120mm_2", "qt_mcppmt"
};
inline constexpr std::array<std::pair<unsigned, const char*>, 12> adcNames{{
    {1, "ac_1st_1"}, {2, "ac_1st_2"}, {5, "ac_2nd_1"}, {6, "ac_2nd_2"},
    {9, "tof_1st_40mm_1"}, {10, "tof_1st_40mm_2"}, {13, "tof_1st_50mm_1"}, {14, "tof_1st_50mm_2"},
    {17, "tof_1st_120mm_1"}, {21, "tof_1st_120mm_2"}, {22, "tof_2nd_50mm_1"}, {25, "tof_2nd_50mm_2"}
}};
} // namespace artbl
