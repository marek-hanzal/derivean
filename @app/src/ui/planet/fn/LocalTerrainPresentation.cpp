#include "ui/planet/fn/LocalTerrainPresentation.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <format>

namespace derivean::application::ui {
std::string localTerrainStatus(const LocalTerrainFrame& terrain) {
    switch (terrain.phase) {
    case LocalTerrainPhase::pending:
        return "Loading local terrain…";
    case LocalTerrainPhase::ready:
        return terrain.flight ? "Flight" : "Local terrain";
    case LocalTerrainPhase::stale:
        return "Updating local terrain…";
    case LocalTerrainPhase::failed:
        return "Local terrain unavailable";
    }
    return {};
}

void displayLocalTerrain(Rml::ElementDocument& document, const PlanetFrame& frame) {
    const bool localTerrain = frame.localTerrain != nullptr;
    element(document, "localTerrain").SetClass("inactive", !localTerrain && !frame.view.selection);
    element(document, "localTerrain").SetClass("chosen", localTerrain);
    if (!localTerrain) {
        label(document, "localTerrain", "Local terrain [V]");
        return;
    }
    const auto& terrain = *frame.localTerrain;
    label(document, "localTerrain",
          std::format("Back to {} [{}]", frame.view.section ? "section" : "globe", terrain.flight ? "V" : "Esc"));
    if (terrain.flight) {
        label(document, "localTerrainStatus",
              std::format("{} · {:.7g} m/s · Esc to close panel", localTerrainStatus(terrain),
                          terrain.flight->speedMetersPerSecond));
    } else {
        label(document, "localTerrainStatus",
              std::format("{} · {:g} m voxels · Esc to return", localTerrainStatus(terrain),
                          engine::voxelGrid::VoxelEdgeMeters));
    }
}
} // namespace derivean::application::ui
