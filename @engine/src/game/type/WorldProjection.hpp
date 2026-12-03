#pragma once

#include "game/type/Game.hpp"

namespace derivean {

void streamColliders(Game& game);
void flushEdits(Game& game);
using TerrainEditOrigins = std::unordered_map<Cell, geometry::Vec3, CellHash>;
void markTerrainChanged(Game& game, std::span<const Cell> changed,
                        const TerrainEditOrigins* origins = nullptr);
bool withinLocalProjection(const geometry::TangentAnchor& anchor, geometry::Vec3 ecef);
void projectScene(Game& game, Frame& frame);
void prepareClouds(Game& game, Frame& frame, bool recentered);
GlobalWeatherMap packGlobalWeatherSnapshot(const weather::SpectralAir& air);
void projectSky(Game& game, Frame& frame, std::optional<double> ground, bool recentered,
                const sim::SphereTerrainColumn* groundColumn = nullptr, bool teleported = false);

} // namespace derivean
