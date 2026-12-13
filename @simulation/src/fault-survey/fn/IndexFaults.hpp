#pragma once

namespace derivean::world {
struct WorldGrid;
}

namespace derivean::simulation::planet {

struct FaultSurvey;

// Index the complete upper edge in trace order. A point on a closed cell
// boundary belongs to every touching cell for lookup, with one marker owner.
// The survey supplies radial frames in stable marker order. A failed
// projection leaves the previous index intact.
[[nodiscard]] bool indexFaults(const world::WorldGrid& grid, FaultSurvey& survey);

} // namespace derivean::simulation::planet
