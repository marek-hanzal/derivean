#pragma once

#include <string>

namespace derivean::engine::surfaceInspection {

// Section 4: direct keys to reproduce the spot in @catalog / @sandbox or to revisit it in the game.
struct SurfaceInspectionIsolationKeys {
    std::string mesoRecipeName;
    std::string catalogSpecimenIdentifier;
    std::string sandboxSceneIdentifier;
    std::string catalogMatterClassArgument;
    std::string reproduction;

    [[nodiscard]] bool operator==(const SurfaceInspectionIsolationKeys&) const = default;
};

} // namespace derivean::engine::surfaceInspection
