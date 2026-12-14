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
    label(document, "localTerrain",
          !localTerrain        ? "Local terrain [V]"
          : frame.view.section ? "Back to section [Esc]"
                               : "Back to globe [Esc]");
    if (localTerrain && frame.localTerrain->flight) {
        label(document, "localTerrainStatus",
              std::format("{} · {:.7g} m/s · Wheel for speed · Esc to return", localTerrainStatus(*frame.localTerrain),
                          frame.localTerrain->flight->speedMetersPerSecond));
    } else if (localTerrain) {
        label(document, "localTerrainStatus",
              std::format("{} · {:g} m voxels · Esc to return", localTerrainStatus(*frame.localTerrain),
                          engine::voxelGrid::VoxelEdgeMeters));
    }
}
} // namespace derivean::application::ui
