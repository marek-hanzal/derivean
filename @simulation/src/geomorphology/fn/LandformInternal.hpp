#pragma once

#include "geomorphology/fn/Landform.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <array>
#include <span>

namespace derivean::grid { struct DetailGrid; }
namespace derivean::channels {
struct ChannelEvolutionContext;
struct Channels;
} // namespace derivean::channels

namespace derivean::geomorphology::detail {

void projectInteriorTarget(const grid::DetailGrid& detail, std::span<const int32_t> vertices,
                           std::span<const landform::LandformColumn> columns, bool globalCols,
                           const std::array<double, 4>& targetCutBulk, landform::Landform& output, int owner,
                           std::array<bool, 4> activeLayers = {true, true, true, true});
void placeRegionalExchange(const grid::DetailGrid& detail,
                           std::span<const landform::LandformColumn> columns,
                           std::span<const landform::LandformFlow> flow,
                           const tectonics::SurfaceExchange& exchange,
                           landform::Landform& output, int owner,
                           double seaLevel = ocean::DryWaterLevel,
                           const std::array<double, 4>& targetCutBulk = {},
                           std::span<const uint8_t> coarseOceanWet = {});
void limitAndReconcileChannels(const AdvanceLandformContext& ctx,
                               const channels::ChannelEvolutionContext& chCtx,
                               const grid::DetailGrid& detail,
                               std::span<const landform::LandformColumn> columns,
                               std::span<const int32_t> ownersToCheck,
                               landform::Landform& target,
                               channels::Channels& channels,
                               std::vector<std::array<double, 4>>& cutBulk);
void reconcileLandform(AdvanceLandformContext& ctx, core::Workers* workers);

} // namespace derivean::geomorphology::detail
