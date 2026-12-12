#pragma once
#include "world-layout/schema/MaterialLayout.hpp"
#include "world-material/schema/MaterialView.hpp"
#include "world-voxel/schema/MetricCube.hpp"

namespace derivean::world {

bool validFill(const MaterialFill& fill, std::size_t count, MaterialState state);
bool preparePatches(MaterialLayout& layout, std::size_t count, MaterialState state);
MetricCube enclosingCube(const MaterialLayout& layout, const MaterialPatch& patch);
std::array<double, 3> framePosition(const MaterialLayout& layout, Vector3Double positionMeters);
bool containsLocalPoint(const MaterialLayout& layout, const MaterialPatch& patch, Vector3Double positionInFrameMeters);
bool containsPoint(const MaterialLayout& layout, const MaterialPatch& patch, Vector3Double positionMeters);

} // namespace derivean::world
