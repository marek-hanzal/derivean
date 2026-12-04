#include "hydrology/fn/ChannelEvolutionInternal.hpp"

#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/ChannelMesh.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/type/Planet.hpp"

#include <algorithm>
#include <array>
#include <functional>
#include <utility>
#include <vector>

namespace derivean::hydrology {

std::shared_ptr<Channels> evolveChannels(
    const planet::Planet& planet, const geomorphology::Landform& bed, const Channels* previous,
    std::span<tectonics::SurfaceExchange> exchange, const geomorphology::LandformDrainage* drainage, double years) {
    if (!previous && !drainage) return {};
    auto next = std::make_shared<Channels>();
    const auto& grid = *planet.grid;
    // Flat generation-stamped face-occupancy list avoids O(faces) per-call vector allocations.
    struct ChannelScratch {
        struct Node {
            int32_t cut{};
            int32_t next{};
        };
        uint32_t gen{};
        std::vector<uint32_t> faceStamp;
        std::vector<int32_t> faceHead;
        std::vector<Node> nodes;
        std::vector<int32_t> faces;
        std::vector<std::pair<double, int32_t>> candidates;
    };
    static thread_local ChannelScratch tls;
    if (tls.faceStamp.size() < grid.triangles.size()) {
        tls.faceStamp.assign(grid.triangles.size(), 0);
        tls.faceHead.assign(grid.triangles.size(), -1);
    }
    if (++tls.gen == 0) {
        std::fill(tls.faceStamp.begin(), tls.faceStamp.end(), 0);
        tls.gen = 1;
    }
    const uint32_t gen = tls.gen;
    tls.nodes.clear();
    auto& faces = tls.faces;

    const auto available = [&](const Channel& channel, std::span<const int32_t> faceList) {
        for (const int32_t f : faceList) {
            if (tls.faceStamp[size_t(f)] != gen) continue;
            for (int32_t node = tls.faceHead[size_t(f)]; node >= 0; node = tls.nodes[size_t(node)].next)
                if (channelsOverlap(channel, next->cuts[size_t(tls.nodes[size_t(node)].cut)])) return false;
        }
        return true;
    };
    const auto place = [&](Channel channel, std::span<const int32_t> faceList) {
        const int32_t cutIndex = int32_t(next->cuts.size());
        for (const int32_t f : faceList) {
            const size_t fi = size_t(f);
            const int32_t prevHead = tls.faceStamp[fi] == gen ? tls.faceHead[fi] : -1;
            const int32_t nodeIdx = int32_t(tls.nodes.size());
            tls.nodes.push_back({cutIndex, prevHead});
            tls.faceStamp[fi] = gen;
            tls.faceHead[fi] = nodeIdx;
        }
        next->cuts.push_back(std::move(channel));
    };
    if (previous) {
        int32_t hint = -1;
        for (Channel channel : previous->cuts) {
            hint = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), hint);
            detail::moveChannel(planet, channel, years, hint);
            const int32_t owner = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), hint);
            hint = owner;
            channelCoarseFaces(grid, channel, faces, owner);
            if (detail::constrainChannel(channel, detail::channelBedCapacity(planet, bed, faces)) && available(channel, faces))
                place(std::move(channel), faces);
        }
    }

    if (drainage) {
        const auto& mesh = *bed.grid;
        auto& candidates = tls.candidates;
        for (int owner = 0; owner < grid.cells; ++owner) {
            auto& removed = exchange[size_t(owner)].removedM3;
            if (removed == std::array<double, 4>{}) continue;
            candidates.clear();
            for (int k = mesh.ownerOffsets[size_t(owner)]; k < mesh.ownerOffsets[size_t(owner + 1)]; ++k) {
                const int32_t a = mesh.ownedVertices[size_t(k)];
                const auto& r = drainage->reach[size_t(a)];
                if (r.downstream < 0 || r.downstream == r.outlet || r.dischargeM3Yr <= 0.0) continue;
                const double grade = double(drainage->elevation[size_t(a)]) - drainage->elevation[size_t(r.downstream)];
                if (grade > 0.0) candidates.emplace_back(r.dischargeM3Yr * grade, a);
            }
            std::sort(candidates.begin(), candidates.end(), std::greater<>());
            for (const auto& [power, vertex] : candidates) {
                if (removed == std::array<double, 4>{}) break;
                auto proposal = detail::makeChannelCandidate(mesh, *drainage, vertex);
                if (proposal.cutAreaM2 <= 0.0) continue;
                channelCoarseFaces(grid, proposal.reach, faces, owner);
                const auto stock = detail::channelBedCapacity(planet, bed, faces);
                if (!stock.stable || stock.head != ocean::DryWaterLevel || !available(proposal.reach, faces)) continue;
                double room = std::min(proposal.maximumDepthM, stock.dryMargin);
                const double depthLimit = room;
                // Only an accepted loss of the same constituent can pay for its local cut.
                for (const size_t layer : {2, 3, 0, 1}) {
                    const double depth = std::clamp(removed[layer] * detail::ChannelBulk[layer] / proposal.cutAreaM2,
                                                    0.0, std::min(room, stock.layers[layer]));
                    proposal.reach.depthM[layer] = depth;
                    room -= depth;
                }
                if (room >= depthLimit) continue;
                for (size_t layer = 0; layer < removed.size(); ++layer)
                    removed[layer] -= std::min(removed[layer], proposal.reach.depthM[layer] * proposal.cutAreaM2 / detail::ChannelBulk[layer]);
                place(std::move(proposal.reach), faces);
            }
        }
    }
    return next->cuts.empty() ? nullptr : next;
}

} // namespace derivean::hydrology
