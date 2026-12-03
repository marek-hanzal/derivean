#pragma once

namespace derivean::water {

// Physical equilibrium state of seasonal lake/river freshwater ice (Stefan 1891; Ashton 1986; Gold 1971).
struct FreshwaterIce {
    double cover{};      // 0..1 continuous ice-sheet coverage (0 = open liquid, 1 = continuous lid)
    double thicknessM{}; // m seasonal black-ice thickness
    bool walkable{};     // true when thicknessM >= 0.10 m (Gold 1971 safe foot-bearing black-ice threshold)
};

} // namespace derivean::water
