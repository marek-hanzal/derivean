import { Fn, If, dot, float, floor, int, ivec2, uint, vec4 } from "three/tsl";
import type { Node } from "three/webgpu";
import { HeightBlocks, NoHeight } from "../../cubes/constant/land";
import { LevelRows } from "../../cubes/constant/levels";
import type { LevelHeights } from "../../cubes/service/LevelHeights";
import type { LevelTable } from "../../cubes/type/LevelTable";

// Reads C1-continuous seabed/beach elevation and smooth multi-column shoreline gradient from LevelHeights
// (`heights.finest`) in a single GPU storage read. Returns `vec4(bedDepth, slopeX, slopeZ, valid)`:
// - `bedDepth`: metres below mean sea+tide level (>0 underwater, <0 dry beach slope above waterline)
// - `(slopeX, slopeZ)`: smooth uphill beach gradient pointing perpendicular into land (Snell refraction normal)
// - `valid`: 1 when covered by LevelHeights, 0 in deep open ocean outside the height ring.
export function sampleShoreField(
  heights: LevelHeights["nodes"] | undefined,
  levels: LevelTable,
  renderXZ: Node<"vec2">,
  seaWorldY: Node<"float">,
): Node<"vec4"> {
  if (!heights) return vec4(80, 0, 0, 0);

  return Fn(() => {
    const result = vec4(80, 0, 0, 0).toVar();
    const measured = uint(heights.finest);
    const first = heights.firsts.element(measured);
    If(first.greaterThanEqual(0), () => {
      const span = levels.node.element(int(measured).mul(LevelRows)).w;
      const place = heights.places.element(measured);
      const colFloat = renderXZ.div(span).add(place.xy);
      const colInt = floor(colFloat);
      const colFrac = colFloat.sub(colInt);
      const at = ivec2(int(colInt.x), int(colInt.y));
      const square = ivec2(int(place.z).add(at.x.shiftRight(5)), int(place.w).add(at.y.shiftRight(5)));
      const spot = int(first).add(square.y.bitAnd(HeightBlocks - 1).mul(HeightBlocks)).add(square.x.bitAnd(HeightBlocks - 1));
      const owner = heights.owners.element(spot).toVar();
      const ours = owner.x.equal(float(square.x)).and(owner.y.equal(float(square.y)));
      const land = heights.columns.element(spot.mul(1024).add(at.y.bitAnd(31).mul(32)).add(at.x.bitAnd(31))).toVar();
      If(ours.and(land.x.greaterThan(NoHeight / 2)), () => {
        const slope = land.zw;
        const smoothGroundY = land.x.add(dot(colFrac.sub(0.5), slope)).mul(span);
        const bedDepth = seaWorldY.sub(smoothGroundY);
        result.assign(vec4(bedDepth, slope.x, slope.y, float(1)));
      });
    });
    return result;
  })();
}
