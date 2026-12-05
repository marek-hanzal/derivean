#include "channels/fn/ChannelEvolutionInternal.hpp"

#include "channels/fn/ChannelMesh.hpp"
#include "core/service/Workers.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"

#include <algorithm>
#include <array>
#include <functional>
#include <utility>
#include <vector>

namespace derivean::channels {

std::shared_ptr<Channels> evolveChannels(
    const ChannelEvolutionContext& ctx, const landform::Landform& bed, const Channels* previous,
    std::span<tectonics::SurfaceExchange> exchange, const landform::LandformDrainage* drainage,
    double years, core::Workers* workers) {
    if (!previous && !drainage) return {};
    auto next = std::make_shared<Channels>();
    const auto& grid = ctx.grid;

    struct PreparedPrev {
        Channel channel;
        std::vector<int32_t> faces;
        bool valid{};
    };
    struct PreparedCandidate {
        detail::ChannelCandidate proposal;
        std::vector<int32_t> faces;
        detail::BedCapacity stock;
    };
    // Flat generation-stamped face-occupancy list avoids O(faces) per-call vector allocations.
    struct ChannelScratch {
        struct Node { int32_t cut{}, next{}; };
        uint32_t gen{};
        std::vector<uint32_t> faceStamp;
        std::vector<int32_t> faceHead;
        std::vector<Node> nodes;
        std::vector<int32_t> faces;
        std::vector<std::pair<double, int32_t>> candidates;
        std::vector<int32_t> activeOwners;
        std::vector<PreparedPrev> prevPrepared;
        std::vector<std::vector<PreparedCandidate>> ownerPrepared;
    };
    static thread_local ChannelScratch tlsStorage;
    auto& tls = tlsStorage;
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

    if (previous && !previous->cuts.empty()) {
        const int prevCount = int(previous->cuts.size());
        if (workers && prevCount >= 32) {
            tls.prevPrepared.resize(size_t(prevCount));
            workers->parallelFor(prevCount, [&](int begin, int end) {
                for (int idx = begin; idx < end; ++idx) {
                    auto& slot = tls.prevPrepared[size_t(idx)];
                    Channel channel = previous->cuts[size_t(idx)];
                    int32_t hint = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), -1);
                    detail::moveChannel(ctx, channel, years, hint);
                    const int32_t owner = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), hint);
                    channelCoarseFaces(grid, channel, slot.faces, owner);
                    slot.valid = detail::constrainChannel(channel, detail::channelBedCapacity(ctx, bed, slot.faces));
                    slot.channel = std::move(channel);
                }
            }, 8);
            for (int idx = 0; idx < prevCount; ++idx) {
                auto& slot = tls.prevPrepared[size_t(idx)];
                if (slot.valid && available(slot.channel, slot.faces))
                    place(std::move(slot.channel), slot.faces);
            }
        } else {
            int32_t hint = -1;
            for (Channel channel : previous->cuts) {
                hint = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), hint);
                detail::moveChannel(ctx, channel, years, hint);
                const int32_t owner = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), hint);
                hint = owner;
                channelCoarseFaces(grid, channel, faces, owner);
                if (detail::constrainChannel(channel, detail::channelBedCapacity(ctx, bed, faces)) && available(channel, faces))
                    place(std::move(channel), faces);
            }
        }
    }

    if (drainage) {
        const auto& mesh = *bed.grid;
        tls.activeOwners.clear();
        for (int owner = 0; owner < grid.cells; ++owner)
            if (exchange[size_t(owner)].removedM3 != std::array<double, 4>{})
                tls.activeOwners.push_back(owner);

        const auto acceptProposal = [&](std::array<double, 4>& removed, detail::ChannelCandidate& proposal,
                                        std::span<const int32_t> faceList, const detail::BedCapacity& stock) {
            if (!stock.stable || stock.head != ocean::DryWaterLevel || !available(proposal.reach, faceList)) return;
            double room = std::min(proposal.maximumDepthM, stock.dryMargin);
            const double depthLimit = room;
            // Only an accepted loss of the same constituent can pay for its local cut.
            for (const size_t layer : {2, 3, 0, 1}) {
                const double depth = std::clamp(removed[layer] * detail::ChannelBulk[layer] / proposal.cutAreaM2,
                                                0.0, std::min(room, stock.layers[layer]));
                proposal.reach.depthM[layer] = depth;
                room -= depth;
            }
            if (room >= depthLimit) return;
            for (size_t layer = 0; layer < removed.size(); ++layer)
                removed[layer] -= std::min(removed[layer], proposal.reach.depthM[layer] * proposal.cutAreaM2 / detail::ChannelBulk[layer]);
            place(std::move(proposal.reach), faceList);
        };

        const int activeCount = int(tls.activeOwners.size());
        if (workers && activeCount >= 16) {
            tls.ownerPrepared.resize(size_t(activeCount));
            workers->parallelFor(activeCount, [&](int begin, int end) {
                std::vector<std::pair<double, int32_t>> localCands;
                std::vector<int32_t> localFaces;
                localCands.reserve(24);
                for (int idx = begin; idx < end; ++idx) {
                    const int owner = tls.activeOwners[size_t(idx)];
                    auto& out = tls.ownerPrepared[size_t(idx)];
                    out.clear();
                    localCands.clear();
                    for (int k = mesh.ownerOffsets[size_t(owner)]; k < mesh.ownerOffsets[size_t(owner + 1)]; ++k) {
                        const int32_t a = mesh.ownedVertices[size_t(k)];
                        const auto& r = drainage->reach[size_t(a)];
                        if (r.downstream < 0 || r.downstream == r.outlet || r.dischargeM3Yr <= 0.0) continue;
                        const double grade = double(drainage->elevation[size_t(a)]) - drainage->elevation[size_t(r.downstream)];
                        if (grade > 0.0) localCands.emplace_back(r.dischargeM3Yr * grade, a);
                    }
                    std::sort(localCands.begin(), localCands.end(), std::greater<>());
                    for (const auto& [power, vertex] : localCands) {
                        auto proposal = detail::makeChannelCandidate(mesh, *drainage, vertex);
                        if (proposal.cutAreaM2 <= 0.0) continue;
                        channelCoarseFaces(grid, proposal.reach, localFaces, owner);
                        const auto stock = detail::channelBedCapacity(ctx, bed, localFaces);
                        if (!stock.stable || stock.head != ocean::DryWaterLevel) continue;
                        out.push_back({std::move(proposal), localFaces, stock});
                    }
                }
            }, 4);
            for (int idx = 0; idx < activeCount; ++idx) {
                auto& removed = exchange[size_t(tls.activeOwners[size_t(idx)])].removedM3;
                for (auto& cand : tls.ownerPrepared[size_t(idx)]) {
                    if (removed == std::array<double, 4>{}) break;
                    acceptProposal(removed, cand.proposal, cand.faces, cand.stock);
                }
            }
        } else {
            auto& candidates = tls.candidates;
            for (int owner : tls.activeOwners) {
                auto& removed = exchange[size_t(owner)].removedM3;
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
                    const auto stock = detail::channelBedCapacity(ctx, bed, faces);
                    acceptProposal(removed, proposal, faces, stock);
                }
            }
        }
    }
    return next->cuts.empty() ? nullptr : next;
}

} // namespace derivean::channels
