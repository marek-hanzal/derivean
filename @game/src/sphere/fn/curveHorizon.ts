import type { Node, UniformNode } from "three/webgpu";
import { cameraPosition, cameraProjectionMatrix, cameraViewMatrix, dot, float, modelWorldMatrix, select, sqrt, vec4 } from "three/tsl";

// Exact spherical horizon drop (m) relative to a horizontal anchor `anchorXZ` (camera XZ or shadow cascade centre XZ).
// Uses the cancellation-free identity sqrt(R² + d²) - R = d² / (R + sqrt(R² + d²)) scaled in km
// so float32 keeps full precision from 1 m out to 260+ km (DREV-045).
export function horizonDropFrom(posXZ: Node<"vec2">, anchorXZ: Node<"vec2">, sphereRadius: UniformNode<"float", number>) {
  const dKm = posXZ.sub(anchorXZ).mul(1e-3);
  const d2 = dot(dKm, dKm);
  const rKm = sphereRadius.mul(1e-3);
  return select(sphereRadius.greaterThan(0), d2.div(rKm.add(sqrt(rKm.mul(rKm).add(d2)))).mul(1000), float(0));
}

export function horizonDrop(world: Node<"vec3">, sphereRadius: UniformNode<"float", number>) {
  return horizonDropFrom(world.xz, cameraPosition.xz, sphereRadius);
}

// Projects a tangent-frame local vertex onto the curved planet sphere in clip space while leaving
// `positionWorld` in the un-curved tangent lattice (preserving exact cube seams, shadows and clipping).
export function curveHorizonVertex(localPos: Node<"vec3">, sphereRadius: UniformNode<"float", number>) {
  const world = modelWorldMatrix.mul(vec4(localPos, 1)).xyz;
  const drop = horizonDrop(world, sphereRadius);
  return cameraProjectionMatrix.mul(cameraViewMatrix.mul(vec4(world.x, world.y.sub(drop), world.z, 1)));
}
