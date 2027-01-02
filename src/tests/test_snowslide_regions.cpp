// SPDX-License-Identifier: GPL-3.0-or-later
#include "snowslide_regions.hpp"
#include <gtest/gtest.h>

namespace
{
constexpr size_t outside = std::numeric_limits<size_t>::max();

TEST(SnowSlideHalo, InteriorRegionsNeedNoHalo)
{
    const boost::mpi::communicator world;
    const auto skip = [](auto&) { ADD_FAILURE() << "No included face has a remote neighbour"; };
    EXPECT_TRUE(snowslide::regions(world, {}, {}, {}, skip).empty());
    const std::vector<std::array<size_t, 3>> edges{{1, outside, outside}, {0, outside, outside}};
    const auto base = static_cast<size_t>(world.rank()) * 2;
    const auto result = snowslide::regions(world, edges, {base + 1, base}, {1, 1}, skip);
    ASSERT_EQ(result.size(), 1u);
    EXPECT_EQ(result[0].id, base);
    EXPECT_EQ(result[0].faces, (std::vector<size_t>{0, 1}));
    EXPECT_EQ(result[0].ranks, std::vector<int>{world.rank()});
}

TEST(SnowSlideHalo, RegionsReconnectAcrossRanksAndStopAtExcludedFaces)
{
    const boost::mpi::communicator world;
    if (world.size() < 2)
        GTEST_SKIP() << "This path crosses a partition twice";

    // Rank 0 owns both ends of 8--6--2. Excluding 3 disconnects 0--3--7
    // from the shared path via 3--6. Additional ranks participate with no faces.
    std::vector<size_t> gid;
    std::vector<std::array<size_t, 3>> edges;
    std::vector<unsigned char> included;
    if (world.rank() == 0)
    {
        gid = {8, 2, 0, 3, 6, 7};
        edges = {{4, outside, outside}, {4, outside, outside}, {3, outside, outside}, {2, 4, 5}};
        included = {1, 1, 1, 0};
    }
    else if (world.rank() == 1)
    {
        gid = {6, 7, 8, 2, 3};
        edges = {{2, 3, 4}, {4, outside, outside}};
        included = {1, 1};
    }
    const auto exchange = [&](std::vector<size_t>& labels)
    {
        // A test halo with one slot per global ID.
        std::array<size_t, 9> send, receive;
        send.fill(outside);
        for (size_t i = 0; i < edges.size(); ++i)
            send[gid[i]] = labels[i];
        boost::mpi::all_reduce(world, send.data(), send.size(), receive.data(), boost::mpi::minimum<size_t>());
        for (size_t i = edges.size(); i < gid.size(); ++i)
            labels[i] = receive[gid[i]];
    };
    const auto result = snowslide::regions(world, edges, gid, included, exchange);
    if (world.rank() > 1)
    {
        EXPECT_TRUE(result.empty());
        return;
    }
    ASSERT_EQ(result.size(), 2u);
    const auto& shared = result[world.rank() == 0 ? 1 : 0];
    EXPECT_EQ(shared.id, 2u);
    EXPECT_EQ(shared.ranks, (std::vector<int>{0, 1}));
    EXPECT_EQ(shared.faces, (world.rank() == 0 ? std::vector<size_t>{0, 1} : std::vector<size_t>{0}));
    const auto& isolated = result[world.rank()];
    EXPECT_EQ(isolated.id, world.rank() == 0 ? 0u : 7u);
    EXPECT_EQ(isolated.ranks, std::vector<int>{world.rank()});
    EXPECT_EQ(isolated.faces, std::vector<size_t>{world.rank() == 0 ? 2u : 1u});
}
} // namespace
