#pragma once
#include "planet-run/service/PlanetRun.hpp"
#include "planet-storage/schema/Operation.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "voxel-view/schema/View.hpp"
#include <SDL3/SDL_rect.h>

namespace derivean::application {
// The snapshot owns every physical input for this image, including its exact sample time.
struct PlanetFrame {
    engine::planetRun::Status status;
    engine::planetView::View view;
    std::optional<engine::planetView::Projection> projection;
    std::optional<engine::planetView::Reading> selection;
    SDL_Rect viewport{};
    float pixelDensity = 1;
    double aspectRatio = 1.6;
    bool inspectorVisible = false;
    std::optional<engine::planetStorage::Operation> storageOperation;
    std::shared_ptr<const LocalTerrainFrame> localTerrain{};
    std::optional<std::string> neighborhoodError{};
    std::optional<engine::planetView::Ray> mapObserver{};
    std::optional<engine::voxelView::View> localCamera{};
};
} // namespace derivean::application
