// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <boost/mpi/communicator.hpp>
#ifdef USE_MPI
#include <boost/mpi/collectives/all_gather.hpp>
#include <boost/mpi/collectives/all_gatherv.hpp>
#include <boost/mpi/collectives/all_reduce.hpp>
#include <boost/mpi/operations.hpp>
#endif

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

namespace snowslide
{
struct Region
{
    size_t id;                 // minimum global face ID across all owners
    std::vector<size_t> faces; // owned local indices
    std::vector<int> ranks;    // world ranks with at least one owned face
};

// Collective on world, including ranks with no included faces. The face adjacency is
// reciprocal, with owned indices first, then ghosts. Exchange fills the ghost labels.
template <class Exchange>
std::vector<Region> regions(const boost::mpi::communicator& world, const std::vector<std::array<size_t, 3>>& edges,
                            const std::vector<size_t>& gid, const std::vector<unsigned char>& included,
                            Exchange exchange)
{
    constexpr size_t none = std::numeric_limits<size_t>::max();
    const size_t n = edges.size();
    std::vector<size_t> piece(n, none), minima, stack;
    std::vector<std::pair<size_t, size_t>> border;

    // Collapse each connected piece on this rank before exchanging any labels.
    for (size_t seed = 0; seed < n; ++seed)
    {
        if (!included[seed] || piece[seed] != none)
            continue;
        const auto k = minima.size();
        minima.push_back(gid[seed]);
        piece[seed] = k;
        stack.push_back(seed);
        while (!stack.empty())
        {
            const auto i = stack.back();
            stack.pop_back();
            minima[k] = std::min(minima[k], gid[i]);
            for (const auto j : edges[i])
            {
                if (j == none)
                    continue;
                if (j >= n)
                    border.emplace_back(i, j);
                else if (included[j] && piece[j] == none)
                {
                    piece[j] = k;
                    stack.push_back(j);
                }
            }
        }
    }

#ifdef USE_MPI
    std::vector<size_t> labels;
    const auto any = [&](bool flag)
    { return boost::mpi::all_reduce(world, static_cast<int>(flag), boost::mpi::maximum<int>()) != 0; };
    bool distributed = false;
    if (world.size() > 1 && any(!border.empty()))
    {
        labels.assign(gid.size(), none);
        // Only cut edges can change the piece minima. A path can cross the
        // same partition repeatedly, so iterate until every rank agrees.
        while (true)
        {
            for (const auto& [i, j] : border)
                labels[i] = minima[piece[i]];
            exchange(labels);
            bool changed = false;
            for (const auto& [i, j] : border)
            {
                auto& id = minima[piece[i]];
                if (labels[j] < id)
                {
                    id = labels[j];
                    changed = true;
                }
            }
            // Global IDs are unique. Any included cut edge must change at
            // least one label on the first pass.
            if (!any(changed))
                break;
            distributed = true;
        }
    }
#endif

    // Separate pieces can reconnect through another rank. Group by final ID,
    // then visit faces in index order to keep the solver layout deterministic.
    std::map<size_t, Region> owned;
    std::vector<Region*> by_piece;
    by_piece.reserve(minima.size());
    for (const auto id : minima)
    {
        auto& region = owned[id];
        region.id = id;
        by_piece.push_back(&region);
    }
    for (size_t i = 0; i < n; ++i)
        if (piece[i] != none)
            by_piece[piece[i]]->faces.push_back(i);

#ifdef USE_MPI
    if (distributed)
    {
        // Advertise one ID per shared region, with rank implicit in gather
        // order. Interior regions and individual face lists never travel.
        std::vector<size_t> shared;
        for (const auto& [i, j] : border)
            if (labels[j] != none)
                shared.push_back(minima[piece[i]]);
        std::sort(shared.begin(), shared.end());
        shared.erase(std::unique(shared.begin(), shared.end()), shared.end());
        std::vector<int> counts;
        boost::mpi::all_gather(world, static_cast<int>(shared.size()), counts);
        std::vector<size_t> ids(std::accumulate(counts.begin(), counts.end(), size_t{}));
        // Boost inspects the first element for the MPI datatype even at count zero.
        boost::mpi::all_gatherv(world, shared.empty() ? &none : shared.data(), ids.data(), counts);
        size_t offset = 0;
        for (int rank = 0; rank < world.size(); ++rank)
            for (int j = 0; j < counts[rank]; ++j)
                if (auto it = owned.find(ids[offset++]); it != owned.end())
                    it->second.ranks.push_back(rank);
    }
#endif

    std::vector<Region> result;
    result.reserve(owned.size());
    for (auto& [id, region] : owned)
    {
        if (region.ranks.empty())
            region.ranks.push_back(world.rank());
        result.push_back(std::move(region));
    }
    return result;
}
} // namespace snowslide
