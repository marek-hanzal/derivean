import { MeshBasicNodeMaterial, type Node, type Texture, type UniformNode, type Vector3 } from "three/webgpu";
import {
  Fn, If, PI, cameraPosition, cameraProjectionMatrix, cameraViewMatrix, clamp, dot, exp2, float, floor, fract, fwidth, int, ivec2, length, luminance, max, min, mix, modelWorldMatrix, positionWorld, smoothstep,
  select, step, textureLoad, uint, varying, vec3, vec4,
} from "three/tsl";
import { GrainCells, GroundRepeat } from "../../scene/constant/grain";
import { groundColor, groundHash } from "../../scene/fn/groundTone";
import { sunlit } from "../../shadow/fn/sunlit";
import type { ShadowNodes } from "../../shadow/type/ShadowNodes";
import { GroundBounce } from "../../sky/constant/air";
import { airFade } from "../../sky/fn/aerial";
import { faceLight } from "../../sky/fn/faceLight";
import { flashlightIrradiance } from "../../sky/fn/flashlight";
import type { SkyNodes } from "../../sky/type/SkyNodes";
import { CoverMass } from "../../snow/constant/cover";
import { snowMass } from "../../snow/fn/snowMass";
import type { SnowNodes } from "../../snow/type/SnowNodes";
import { SnowHolds } from "../constant/land";
import { Face } from "../constant/layout";
import { LevelRows } from "../constant/levels";
import type { LevelHeights } from "../service/LevelHeights";
import type { LevelTable } from "../type/LevelTable";
import { faceNodes } from "./faceNodes";
import { landNormal } from "./landNormal";
import { levelClip, levelRows } from "./levelClip";
import { horizonDrop } from "../../sphere/fn/curveHorizon";

export interface CubeLook {
  sky: SkyNodes;
  levels: LevelTable;
  // The world's materials by id: colour, and in alpha whether the material is loose grains (groundPalette).
  palette: Texture;
  // The render origin within one repeat of the ground's variation.
  anchor: UniformNode<"vec3", Vector3>;
  shadow: ShadowNodes;
  // Absent in a world that has no snow to draw.
  snow?: SnowNodes;
  // The far levels' ground heights (LevelHeights). Without them faces take only their own light and risers no snow.
  land?: LevelHeights["nodes"];
  // Material id of incandescent Magma (-1 if absent) for self-lit volcanic emission.
  magmaId?: number;
  // When false, omits fragment `levelClip` (`Discard()`), unlocking full hardware Early-Z on strictly interior buckets.
  clip?: boolean;
}

// How much of the sky's light a corner keeps with one, two and three of its neighbours solid.
const Open = 0.82;
// Metres of a cube's edge up to which thin snow covers a cube whole or not at all, and from which its top takes
// the snow's share of its colour.
const SnowWhole = 0.5;
const SnowMean = 1;

// The one look of ground at every cube size, voxels and far levels alike: the material's colour varied as ground
// is, each cube a shade of its own with a seam round it and specks within, lit flat by sky and sun with its
// corners darkened by the neighbours the engine counted there, shadowed by the cubes between it and the sun, and
// faded by the air. Nothing is smoothed: a face is lit by its own normal and, on a coarse cube, partly by the slope
// of the land the cube stands for (landNormal), one light for the whole face. The simulation's snow lies on the tops
// of the cubes, and on the risers of ground gentle enough for it to lie on (landNormal). Where it is thin, a small
// cube is whole or bare, and the share of such cubes it covers is its share of the ground; the top of a cube a
// metre or more across stands for that much ground, so it takes the mean of it, the snow's share of its colour.
// That is what the small cubes average to, and it does not scatter the far view with white flecks.
export function cubeSurface({ sky, levels, palette, anchor, shadow, snow, land, magmaId = -1, clip = true }: CubeLook) {
  const material = new MeshBasicNodeMaterial({ fog: false });
  const face = faceNodes();
  material.positionNode = face.corner;
  // Vertex-stage conservative LOD box + zeroed-hole + behind-camera culling: collapses strictly hidden quads
  // before rasterization and gates both vertex `snowMass` lookups so millions of culled triangles cost ~0 GPU time.
  const vFirst = int(face.level).mul(LevelRows);
  const vRow = (index: number): Node<"vec4"> => levels.node.element(vFirst.add(index));
  const vEdge = vRow(0).w;
  const vYEdge = vRow(3).w;
  const vMidWorld = modelWorldMatrix.mul(vec4(face.middle, 1)).xyz;
  const vPad = vec3(vEdge, vYEdge, vEdge).mul(face.halfSpan.add(0.55));
  const vMaxOut = select(vRow(4).w.greaterThan(0), float(0), vRow(1).w);
  const vPast = max(vRow(0).xyz.sub(vMidWorld), vMidWorld.sub(vRow(1).xyz)).sub(vPad);
  const vOutsideOwn = max(max(vPast.x, vPast.y), vPast.z).greaterThan(vMaxOut);
  const vWithin = vMidWorld.sub(vRow(2).xyz).min(vRow(3).xyz.sub(vMidWorld)).sub(vPad);
  const vInsideFiner = min(min(vWithin.x, vWithin.y), vWithin.z).greaterThan(vRow(5).w);
  const vMidDrop = horizonDrop(vMidWorld, sky.sphereRadius);
  const vMidViewZ = cameraViewMatrix.mul(vec4(vMidWorld.x, vMidWorld.y.sub(vMidDrop), vMidWorld.z, 1)).z;
  const vBehind = vMidViewZ.greaterThan(length(vPad).add(1.0));
  const vAlive = face.held.and(vOutsideOwn.not()).and(vInsideFiner.not()).and(vBehind.not());

  material.vertexNode = Fn(() => {
    const out = vec4(2, 2, 2, 1).toVar();
    If(vAlive, () => {
      const world = modelWorldMatrix.mul(vec4(face.corner, 1)).xyz;
      const drop = horizonDrop(world, sky.sphereRadius);
      out.assign(cameraProjectionMatrix.mul(cameraViewMatrix.mul(vec4(world.x, world.y.sub(drop), world.z, 1))));
    });
    return out;
  })();

  // Snow changes little across a quad, so it is read at the corners of surviving top faces only.
  const snowed = snow && varying(Fn(() => {
    const mass = float(0).toVar();
    If(face.top.and(vAlive), () => { mass.assign(snowMass(snow, positionWorld, sky.airSea)); });
    return mass;
  })(), "vSnow");
  // The snow round a face, one value for the whole face, read at its middle on surviving faces only.
  const around = snow && varying(Fn(() => {
    const mass = float(0).toVar();
    If(vAlive, () => { mass.assign(snowMass(snow, vMidWorld, sky.airSea)); });
    return mass;
  })(), "vSnowAround");
  material.colorNode = Fn(() => {
    const { row, edge, yEdge } = levelRows(levels, face);
    const edgeVec = vec3(edge, yEdge, edge);
    const normal = face.normal.normalize();
    const inside = positionWorld.sub(normal.mul(edgeVec.mul(0.01)));
    if (clip) levelClip(row, inside, 2, row(1).w, undefined, true);

    const fromEye = positionWorld.sub(cameraPosition);
    const range = length(fromEye);
    const texel = textureLoad(palette, ivec2(int(face.field(Face.material)), 0));
    const loose = texel.a;
    // Cubes of every level lie on one lattice from the world's origin, which the anchor carries into render space.
    // A cube's grain repeats after `repeat` cubes, so only the anchor's place within one repeat is added before
    // the division: the whole anchor would cost a voxel's cell its last bits.
    const repeat = min(float(GrainCells), float(GroundRepeat).div(edge));
    const near = anchor.sub(repeat.mul(edgeVec).mul(floor(anchor.div(repeat.mul(edgeVec)))));
    const cell = inside.add(near).div(edgeVec);
    const pixel = max(max(fwidth(cell.x), fwidth(cell.y)), fwidth(cell.z));
    const cube = floor(cell);
    const wrapped = (cells: typeof cube, scale: number) => cells.sub(repeat.mul(scale).mul(floor(cells.div(repeat.mul(scale)))));
    const own = groundHash(wrapped(cube, 1));
    // A cube is one piece of ground: it takes the ground's variation at its middle, a tone of its own, and a
    // faint seam round its faces. What it is made of shows within it as specks a quarter and a twelfth of it
    // across, with the odd pale stone and dark pit among them: plain in loose grains, faint on a face of rock.
    // Each of these is gone before it is smaller than a pixel.
    const tone = float(1).toVar();
    If(pixel.lessThan(0.57), () => {
      const within = min(fract(cell), fract(cell).oneMinus()).add(normal.abs());
      const seam = smoothstep(0.015, 0.09, min(min(within.x, within.y), within.z));
      tone.addAssign(smoothstep(0.14, 0.57, pixel).oneMinus().mul(own.sub(0.5).mul(mix(0.08, 0.14, loose)).sub(seam.oneMinus().mul(0.04))));
    });
    If(pixel.lessThan(0.12), () => {
      const coarse = groundHash(wrapped(floor(cell.mul(4)), 4));
      const fines = groundHash(wrapped(floor(cell.mul(12)).add(7), 12));
      tone.addAssign(coarse.sub(0.5).mul(0.6).add(step(0.94, coarse).mul(0.5)).sub(step(coarse, 0.07).mul(0.5))
        .mul(smoothstep(0.04, 0.12, pixel).oneMinus()).add(fines.sub(0.5).mul(smoothstep(0.015, 0.04, pixel).oneMinus()))
        .mul(mix(0.07, 0.2, loose)));
    });
    const bare = groundColor(texel.rgb, cube.add(0.5).mul(edgeVec).add(anchor.sub(near)), loose, range, edge).mul(tone);
    // Skip all 4-cascade shadow PCF taps + cloud shadows on faces strictly turned away from the sun (ndl == 0).
    const lit = float(0).toVar();
    If(dot(normal, sky.sunDirection).greaterThan(0), () => {
      lit.assign(sunlit(shadow, positionWorld.add(normal.mul(edgeVec.mul(0.038)))));
    });
    // A riser on ground the snow lies on is the stair the lattice cuts into a covered slope, so it takes the snow
    // round it as a top does; on ground steeper than snow holds on it stays bare rock.
    const riser = normal.y.abs().lessThan(0.5);
    const stands = land && landNormal(land, levels, face.field(Face.level), edge, inside,
      (point) => sunlit(shadow, point), normal.y.greaterThan(0.5), lit, around && riser.and(around.greaterThan(0)));
    const onRiser = stands && around ? select(riser, clamp(around.div(CoverMass), 0, 1), float(0))
      .mul(smoothstep(SnowHolds[0], SnowHolds[1], stands.steep).oneMinus()) : float(0);
    const share = snowed ? max(clamp(snowed.div(CoverMass), 0, 1), onRiser) : float(0);
    // The cube's own number, turned so that it is not the one its tone was drawn from.
    const white = snow && snowed ? mix(step(fract(own.mul(7.31).add(0.37)), share.sub(1e-4)), share, smoothstep(SnowWhole, SnowMean, edge)) : float(0);
    const ground = snow ? mix(bare, vec3(tone.mul(0.25).add(0.75)).mul(snow.color), white) : bare;
    const albedo = mix(ground, vec3(0.6), sky.plain);

    // Corner occlusion, two bits a corner, blended across the quad: exact, because a quad is only stretched
    // along an axis its occlusion does not change on.
    const corner = (index: number) => float(face.field(Face.occlusion).shiftRight(uint(index * 2)).bitAnd(uint(3)));
    const across = clamp(face.across, 0, 1);
    const open = exp2(mix(mix(corner(0), corner(1), across.x), mix(corner(2), corner(3), across.x), across.y).mul(Math.log2(Open)));
    // Snow sends back far more of the light than bare ground: the bounce takes its share of the snow's colour.
    // Plain shading keeps its neutral bounce.
    const fallen = luminance(sky.groundLight).div(GroundBounce);
    const below = snow && around ? mix(sky.groundLight, vec3(fallen).mul(snow.color), clamp(around.div(CoverMass), 0, 1).mul(sky.plain.oneMinus())) : undefined;
    const itself = faceLight(sky, normal, open, lit, below);
    const skyLit = stands ? mix(itself, faceLight(sky, stands.normal, open, stands.lit, below), stands.share) : itself;
    const beamNorm = stands ? mix(normal, stands.normal, stands.share).normalize() : normal;
    const light = skyLit.add(flashlightIrradiance(sky, positionWorld, beamNorm).mul(sky.plain.oneMinus()));
    const isMagma = magmaId >= 0 ? select(face.field(Face.material).equal(uint(magmaId)), float(1), float(0)) : float(0);
    const heat = clamp(own.mul(0.75).add(0.25), 0.25, 1.0);
    const magmaGlow = mix(vec3(1.15, 0.16, 0.02), vec3(3.2, 1.05, 0.16), heat).mul(isMagma);
    const radiance = mix(albedo.mul(light).div(PI), magmaGlow, isMagma);
    return vec4(airFade(sky, radiance, fromEye, range), 1);
  })();
  return material;
}
