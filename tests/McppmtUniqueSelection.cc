#include "TimestampTools.h"
#include "UniqueTimestampSelector.h"

#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>

namespace {
void require(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

AmaneqChannelTimes data(std::initializer_list<Time> lr0, std::initializer_list<Time> lr1,
                        std::initializer_list<Time> hr8)
{
    AmaneqChannelTimes result;
    const auto fill = [&](Source board, unsigned channel, std::initializer_list<Time> times) {
        auto& out = result.samples[board][channel];
        for (const auto ns : times) {
            Timestamp hit{ns * ticksPerNs, static_cast<Time>(out.size())};
            hit.channel = channel;
            out.push_back(hit);
        }
    };
    fill(lr, 0, lr0); fill(lr, 1, lr1); fill(hr, 8, hr8);
    return result;
}

void verify(const std::vector<McppmtCoincidence>& events, Time window)
{
    std::array<std::set<const Timestamp*>, 3> seen;
    Time previous = std::numeric_limits<Time>::min();
    for (const auto& event : events) {
        require(event.hr8->time >= previous, "references must be chronological");
        previous = event.hr8->time;
        require(std::abs(event.lr0->time - event.hr8->time) <= window, "LR0 outside MCP window");
        require(std::abs(event.lr1->time - event.hr8->time) <= window, "LR1 outside MCP window");
        const Timestamp* hits[3]{event.lr0, event.lr1, event.hr8};
        for (unsigned i = 0; i < 3; ++i) require(seen[i].insert(hits[i]).second, "hit reused");
    }
}

void run()
{
    constexpr auto window = 100 * ticksPerNs;
    {
        const auto input = data({0}, {200}, {100});
        const auto selected = findUniqueMcppmtCoincidences(input, window);
        require(selected.size() == 1, "both +/-100 ns endpoints must be included");
        require(findMcppmtCoincidences(input, window).empty(), "legacy span must retain its old meaning");
        verify(selected, window);
    }
    {
        const auto input = data({125}, {125}, {100, 150});
        const auto selected = findUniqueMcppmtCoincidences(input, window);
        require(selected.size() == 1 && selected[0].hr8->time == 100 * ticksPerNs, "first reference owns shared hits");
        verify(selected, window);
    }
    {
        const auto input = data({120, 180}, {120, 180}, {100, 150});
        const auto selected = findUniqueMcppmtCoincidences(input, window);
        require(selected.size() == 2, "use nearest remaining alternative in overlapping windows");
        require(selected[1].lr0->time == 180 * ticksPerNs, "used nearest hit was not skipped");
        verify(selected, window);
    }
    {
        const auto input = data({80}, {180}, {0, 90});
        const auto selected = findUniqueMcppmtCoincidences(input, window);
        require(selected.size() == 1 && selected[0].hr8->time == 90 * ticksPerNs,
                "rejected reference must not consume its partial coincidence");
        verify(selected, window);
    }
    {
        auto input = data({0}, {200}, {100});
        --input.samples[lr].at(0)[0].time;
        require(findUniqueMcppmtCoincidences(input, window).empty(), "one tick beyond the window must be excluded");
    }
    {
        const auto input = data({100, 100}, {100, 100}, {100, 100});
        const auto selected = findUniqueMcppmtCoincidences(input, 0);
        require(selected.size() == 2, "distinct hits at identical timestamps are not duplicates");
        verify(selected, 0);
    }
    {
        const auto input = data({}, {0}, {0});
        require(findUniqueMcppmtCoincidences(input, window).empty(), "both LR channels must be present");
    }
    {
        const auto input = data({0, 200}, {0, 200}, {100});
        const auto selected = findUniqueMcppmtCoincidences(input, window);
        require(selected[0].lr0->time == 0, "equidistant hits must prefer the earlier timestamp");
    }
    {
        const auto input = data({0, 90, 150}, {0, 90, 150}, {0, 90, 150});
        const auto selected = findUniqueMcppmtCoincidences(input, 0, window);
        require(selected.size() == 2 && selected[1].hr8->time == 150 * ticksPerNs,
                "rejected MCP hit must not extend the 100 ns veto");
        const auto legacy = findMcppmtCoincidences(input, 0, window);
        require(legacy.size() == 2 && legacy[1].hr8->time == 150 * ticksPerNs, "legacy physical events need the same accepted-MCP veto");
    }
    {
        auto input = data({0, 100, 100}, {0, 100, 100}, {0, 100, 100});
        ++input.samples[lr].at(0)[2].time; ++input.samples[lr].at(1)[2].time; ++input.samples[hr].at(8)[2].time;
        const auto selected = findUniqueMcppmtCoincidences(input, 0, window);
        require(selected.size() == 2 && selected[1].hr8->time == 100 * ticksPerNs + 1,
                "exactly 100 ns must be rejected and one tick beyond accepted");
    }
    {
        const auto input = data({0, 100}, {0, 100}, {0, 50, 151});
        const auto selected = findUniqueMcppmtCoincidences(input, 51 * ticksPerNs, window);
        require(selected.size() == 2 && selected[1].hr8->time == 151 * ticksPerNs,
                "vetoed MCP must not consume LR hits needed by the next valid event");
    }
    {
        const auto input = data({0, 50}, {50}, {0, 50});
        const auto selected = findUniqueMcppmtCoincidences(input, 0, window);
        require(selected.size() == 1 && selected[0].hr8->time == 50 * ticksPerNs,
                "failed LR coincidence must not start a veto");
    }
    {
        const auto input = data({0, 0}, {0, 0}, {0, 0});
        require(findUniqueMcppmtCoincidences(input, 0, window).size() == 1, "same-time later MCP must be vetoed");
        require(findUniqueMcppmtCoincidences(input, 0).size() == 2, "disabled veto must preserve the old control selection");
    }
    {
        // Correction must affect candidate choice, not only the plotted difference.
        const auto input = data({32, 100}, {37, 100}, {100});
        const auto selected = findUniqueMcppmtCoincidences(input, 10*ticksPerNs, std::nullopt, {68., 63.});
        require(selected.size()==1 && selected[0].lr0->time==32*ticksPerNs && selected[0].lr1->time==37*ticksPerNs,
                "LR offsets were not applied before nearest-hit selection");
        require(selected[0].lr0->time==input.samples[lr].at(0)[0].time, "raw LR timestamps must be retained");
    }
    {
        auto input = data({22}, {47}, {100});
        require(findUniqueMcppmtCoincidences(input, 10*ticksPerNs, std::nullopt, {68.,63.}).size()==1,
                "corrected +/-10 ns endpoints must be accepted");
        --input.samples[lr].at(0)[0].time;
        require(findUniqueMcppmtCoincidences(input, 10*ticksPerNs, std::nullopt, {68.,63.}).empty(),
                "one tick beyond corrected window must be rejected");
    }
    {
        const auto input = data({32,33}, {37,38}, {100,101});
        const auto selected=findUniqueMcppmtCoincidences(input, 10*ticksPerNs, std::nullopt, {68.25L,62.75L});
        require(selected.size()==2 && selected[0].lr0!=selected[1].lr0 && selected[0].lr1!=selected[1].lr1,
                "fractional LR corrections broke uniqueness");
        require(findUniqueMcppmtCoincidences(input, 10*ticksPerNs, 100*ticksPerNs, {68.,63.}).size()==1,
                "corrected LR selection must retain accepted-MCP veto");
    }
    {
        const auto input = data({100, 101, 102}, {}, {});
        UniqueTimestampSelector selector(input.samples[lr].at(0));
        const auto* corrected = selector.closest(80 * ticksPerNs, 0, -20 * ticksPerNs);
        require(corrected && corrected->time == 100 * ticksPerNs, "corrected HR time comparison failed");
        selector.consume(corrected);
        require(!selector.closest(80 * ticksPerNs, 0, -20 * ticksPerNs), "corrected hit was reused");
        const auto* past = selector.closestPast(101 * ticksPerNs, ticksPerNs);
        require(past && past->time == 101 * ticksPerNs, "past endpoint lookup failed");
        selector.consume(past);
        require(!selector.closestPast(101 * ticksPerNs, 100 * ticksPerNs), "future RAYRAW hit selected");
        bool rejected = false;
        try { selector.consume(past); } catch (const std::logic_error&) { rejected = true; }
        require(rejected, "double consumption must fail");
    }
}
}

int main()
{
    try {
        run();
        std::cout << "MCP-PMT selection: boundary, overlap, alternative, rollback and uniqueness checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
