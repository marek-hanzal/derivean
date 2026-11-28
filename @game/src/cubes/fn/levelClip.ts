import { Discard, If, float, int, max } from "three/tsl";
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

// Leaves a fragment to the level that owns its place: a level is drawn inside its own box plus `beyond` overlap
// (sealed cleanly by the coarser level's geometric `capFaces` skirts — zero screen-space dither noise or GTAO
// depth-checkerboard scars on steep canyon walls) and outside the box of the next finer level.
export function levelClip(row: (index: number) => Node<"vec4">, inside: Node<"vec3">, leaves: 2 | 4, beyond: Node<"float"> | number,
  finest?: Node<"float">) {
  const past = max(row(0).xyz.sub(inside), inside.sub(row(1).xyz));
  const outDist = max(max(past.x, past.y), past.z);
  const beyondNode = typeof beyond === "number" ? float(beyond) : beyond;
  If(outDist.greaterThan(beyondNode), () => { Discard(); });

  const within = inside.sub(row(leaves).xyz).min(row(leaves + 1).xyz.sub(inside));
  const left = within.x.min(within.y).min(within.z).greaterThan(0);
  If(finest ? left.and(row(leaves).w.greaterThanEqual(finest)) : left, () => { Discard(); });
}
