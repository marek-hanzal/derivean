#pragma once

namespace derivean::engine::test {

// Verifies Kozeny-Carman + Snow (1969) permeability laws, differential stratified incision producing stepped benches
// and cuestas vs uniform control, conservative solid volume balance, subsurface fluid mass balance and outcrop
// seepage localization at the permeable/low-permeability contact, and bit-exact 1T == 4T WorkQueue determinism.
[[nodiscard]] bool checkMesoscaleIncision();

} // namespace derivean::engine::test
