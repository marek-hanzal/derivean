#pragma once
#include "matter-section/schema/SectionPassage.hpp"
#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"
#include <optional>
#include <unordered_map>

namespace derivean::world {
using FaceCorners = std::array<Vector3Double, 3>;
using SectionPassages = std::unordered_map<std::uint32_t, std::vector<SectionPassage>>;

std::optional<FaceCorners> coplanarFace(const FaceCorners& reference, const MaterialVolume& volume);
SpaceBox closedFaceBounds(const FaceCorners& face, SpaceBox coverage);
Vector3Double sectionDirection(Vector3Double normal, bool positive);
void retainConnectedPatches(SectionReading& reading, double area, std::vector<SectionPatch>& patches,
                            std::uint32_t opposite, const MatterSnapshot& snapshot, SectionPassages& passages);
} // namespace derivean::world
