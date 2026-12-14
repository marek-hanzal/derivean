#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Source.hpp"

namespace derivean::application {
[[nodiscard]] inline engine::planetView::Source planetSource(const engine::planetRun::Snapshot& snapshot) {
    return {snapshot.sample->matter, snapshot.material, snapshot.mechanics, snapshot.reference};
}
} // namespace derivean::application
