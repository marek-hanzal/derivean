#pragma once

namespace derivean::world {
struct WorldGrid;
}

namespace derivean::simulation::planet {

struct FaultSurvey;

// Index the full centreline and the projected gap where both walls overlap.
// Include every touching cell once per trace, with one owner for its centre.
// The survey supplies radial frames in stable marker order. A failed
// projection leaves the previous index intact.
[[nodiscard]] bool indexFaults(const world::WorldGrid& grid, FaultSurvey& survey);

} // namespace derivean::simulation::planet
