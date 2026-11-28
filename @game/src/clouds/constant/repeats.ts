// Metres after which each noise repeats. Broad shapes (storm cells, sheets) share one field through all bands so
// a tower stays in one piece; small shapes have one per band, low to high. The small repeats are whole multiples
// of the detail repeat, which lets detail reuse their offsets.
export const BroadRepeat = 42000;
export const SmallRepeats = [4800, 3600, 2600] as const;
export const DetailRepeat = 420;
// Natural jet-stream elongation for feathery cirrus wisps & fallstreaks (kept moderate so bands curve organically).
export const StreakStretch = 2.3;
