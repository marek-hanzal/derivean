import { Discard, If, dot, float, fract, int, max, screenCoordinate, select, smoothstep, vec2 } from "three/tsl";
import type { Node } from "three/webgpu";
import { Face } from "../constant/layout";
import { LevelRows } from "../constant/levels";
import type { LevelTable } from "../type/LevelTable";
import type { FaceNodes } from "./faceNodes";

// The rows of a fragment's level, its horizontal cube edge and its vertical step size (`yEdge`).
export function levelRows(table: LevelTable, face: FaceNodes) {
  const first = int(face.field(Face.level)).mul(LevelRows);
  const row = (index: number): Node<"vec4"> => table.node.element(first.add(index));
  return { row, edge: row(0).w, yEdge: row(3).w };
}

// Leaves a fragment to the level that owns its place: a level is drawn inside its own box and outside the box of
// the next finer one. When `dither` is true (visible terrain), adjacent LOD boundaries cross-fade seamlessly via
// complementary screen-space Interleaved Gradient Noise (IGN) across a shared overlap strip (`row(4).w` outer,
// `row(5).w` inner), while shadow casters (`dither = false`) keep full `beyond` overlap without seam leaks.
export function levelClip(row: (index: number) => Node<"vec4">, inside: Node<"vec3">, leaves: 2 | 4, beyond: Node<"float"> | number,
  finest?: Node<"float">, dither = false) {
  const past = max(row(0).xyz.sub(inside), inside.sub(row(1).xyz));
  const outDist = max(max(past.x, past.y), past.z);
  const outerFade = row(4).w;
  const beyondNode = typeof beyond === "number" ? float(beyond) : beyond;
  const maxOut = dither ? select(outerFade.greaterThan(0), float(0), beyondNode) : beyondNode;
  If(outDist.greaterThan(maxOut), () => { Discard(); });

  const within = inside.sub(row(leaves).xyz).min(row(leaves + 1).xyz.sub(inside));
  const penInner = within.x.min(within.y).min(within.z);

  if (!dither) {
    const left = penInner.greaterThan(0);
    If(finest ? left.and(row(leaves).w.greaterThanEqual(finest)) : left, () => { Discard(); });
    return;
  }

  const ign = fract(float(52.9829189).mul(fract(dot(screenCoordinate.xy, vec2(0.06711056, 0.00583715)))));
  const penOuter = outDist.negate();
  If(outerFade.greaterThan(0).and(penOuter.lessThan(outerFade)), () => {
    const fadeOut = smoothstep(outerFade, float(0), penOuter);
    If(fadeOut.greaterThan(ign), () => { Discard(); });
  });

  const innerFade = row(5).w;
  If(penInner.greaterThan(0), () => {
    If(innerFade.lessThanEqual(0).or(penInner.greaterThanEqual(innerFade)), () => {
      Discard();
    }).Else(() => {
      // Tiny +0.015 overlap bias prevents grazing-angle single-pixel sky pinholes between differing vertical steps.
      const fadeIn = smoothstep(innerFade, float(0), penInner);
      If(fadeIn.add(0.015).lessThanEqual(ign), () => { Discard(); });
    });
  });
}
