// Static architectural hygiene gate for DeRivean (#64 / MR-5).
// Cross-platform Node.js (macOS + Windows) — run via `mise -C @simulation run hygiene` and
// automatically inside `mise -C @simulation run test`.
//
// Enforces:
//   1. Exact 34 acyclic micro-domains in @simulation/src/ (zero Tarjan SCC cycles).
//   2. Handwritten @simulation/src/ files <= 250 lines.
//   3. Zero `using namespace` in @simulation/src/**/*.hpp.
//   4. Zero `std::` transcendentals (including std::hypot) in @simulation/src/.
//   5. Zero `DefaultGridLevel`, `icoLevel`, `fromLegacyLevel`, or `EarthL5Reference` in @simulation/src/,
//      and zero `grid.level` / `->level` inside domain physics.
//   6. Zero unapproved `meanSpacing` physical gates inside domain physics.
//   7. Full external encapsulation in @engine/src/, @render/src/, and @app/src/.
import {existsSync, readdirSync, readFileSync} from "node:fs";
import {dirname, join, relative, resolve, sep} from "node:path";
import {fileURLToPath} from "node:url";

const simDir = resolve(dirname(fileURLToPath(import.meta.url)), "..");
const repoRoot = resolve(simDir, "..");
const simSrc = join(simDir, "src");

function posixRel(base, full) {
    return relative(base, full).split(sep).join("/");
}

function walkCpp(dir, out = []) {
    if (!existsSync(dir)) return out;
    for (const entry of readdirSync(dir, {withFileTypes: true})) {
        const full = join(dir, entry.name);
        if (entry.isDirectory()) walkCpp(full, out);
        else if (entry.isFile() && (entry.name.endsWith(".hpp") || entry.name.endsWith(".cpp"))) out.push(full);
    }
    return out;
}

// Strips // and /* */ comments while preserving newline count for exact line numbers.
function stripComments(text) {
    let out = "";
    let i = 0;
    const n = text.length;
    while (i < n) {
        const c = text[i];
        const next = i + 1 < n ? text[i + 1] : "";
        if (c === "/" && next === "/") {
            while (i < n && text[i] !== "\n") ++i;
        } else if (c === "/" && next === "*") {
            i += 2;
            while (i < n && !(text[i] === "*" && text[i + 1] === "/")) {
                if (text[i] === "\n") out += "\n";
                ++i;
            }
            i += 2;
        } else if (c === "R" && next === '"' && (i === 0 || !/[A-Za-z0-9_]/.test(text[i - 1]))) {
            // C++11 raw string literal R"delim(...)delim"
            const paren = text.indexOf("(", i + 2);
            if (paren !== -1 && paren - (i + 2) <= 16) {
                const delim = text.slice(i + 2, paren);
                const endTok = ")" + delim + '"';
                const endPos = text.indexOf(endTok, paren + 1);
                if (endPos !== -1) {
                    const chunk = text.slice(i, endPos + endTok.length);
                    out += chunk;
                    i = endPos + endTok.length;
                    continue;
                }
            }
            out += c;
            ++i;
        } else if (c === '"') {
            out += c;
            ++i;
            while (i < n && text[i] !== '"') {
                if (text[i] === "\\" && i + 1 < n) {
                    out += text[i] + text[i + 1];
                    i += 2;
                } else {
                    out += text[i++];
                }
            }
            if (i < n) out += text[i++];
        } else if (c === "'") {
            const prev = i > 0 ? text[i - 1] : "";
            const prev2 = i > 1 ? text[i - 2] : "";
            // C++14 digit separator sits inside a numeric literal (not u8'x', u'x', U'x', L'x').
            const isCharPrefix = (prev === "8" && prev2 === "u") || prev === "u" || prev === "U" || prev === "L";
            const isDigitSep = !isCharPrefix && /[0-9A-Fa-f]/.test(prev) && /[0-9A-Fa-f]/.test(next);
            out += c;
            ++i;
            if (!isDigitSep) {
                while (i < n && text[i] !== "'") {
                    if (text[i] === "\\" && i + 1 < n) {
                        out += text[i] + text[i + 1];
                        i += 2;
                    } else {
                        out += text[i++];
                    }
                }
                if (i < n) out += text[i++];
            }
        } else {
            out += c;
            ++i;
        }
    }
    return out;
}

const failures = [];
const domains = readdirSync(simSrc, {withFileTypes: true})
    .filter((e) => e.isDirectory())
    .map((e) => e.name)
    .sort();
const domainSet = new Set(domains);

if (domains.length !== 34) failures.push(`Expected 34 micro-domains in @simulation/src/, found ${domains.length}`);

// Allowed level references: grid/ ownership, geomorphology/ reference regrid, nested-icosahedral
// geometric multigrid hierarchy setup, and explicit planet/ checkpoint & globe cache files.
const levelAllowedFiles = new Set([
    "geomorphology/fn/HypsometryRegrid.cpp",
    "isostasy/fn/FlexuralMultigridSetup.cpp",
    "rheology/fn/LidMultigridHierarchy.cpp",
    "planet/fn/GlobeTopology.cpp",
    "planet/fn/PlanetSummary.cpp",
]);

// Audited numerical/geometric/diagnostic meanSpacing uses (zero physical law gates).
// Key: relative path under @simulation/src/, Value: exact approved occurrence ceiling.
const meanSpacingAllowed = new Map([
    ["channels/fn/RiverSample.cpp", 1],            // Nyquist footprint LOD cutoff (0.5 * detail.meanSpacing)
    ["coast/fn/CoastFetch.cpp", 1],                // Nyquist ray-march step (0.5 * grid.meanSpacing)
    ["geomorphology/fn/MeasureHypsometry.cpp", 3], // Diagnostic comparison span & ETOPO1 filter trigger
    ["geomorphology/fn/MeasureOrogensBasins.cpp", 1], // Diagnostic minimum arc-width display floor
    ["hydrology/fn/ErodeRivers.cpp", 3],           // Fallback reach length when edge missing & channel width cell cap
    ["hydrology/fn/FluvialEntrainment.cpp", 1],    // Fallback reach length when edge missing
    ["hydrology/fn/GlacialErosion.cpp", 1],        // Fallback reach length when edge missing
    ["hydrology/fn/HillslopeErosion.cpp", 1],      // Fallback reach length when edge missing
    ["hydrology/fn/RiverMouths.cpp", 1],           // Fallback reach length when edge missing
    ["landform/fn/LandformDrainage.cpp", 1],       // Unit-discharge normalization within parent cell
    ["landform/fn/LandformSample.cpp", 1],         // Nyquist footprint LOD filter
    ["planet/fn/BuildGlobeMesh.cpp", 2],           // Display globe mesh edge-length LOD target
    ["tectonics/fn/AdvectedFaults.cpp", 2],        // Explicit RK2 advection CFL substep count
    ["tectonics/fn/CrustTransportGeometry.cpp", 1], // Dimensionless Voronoi least-squares stencil normalization
    ["tectonics/fn/SubductionShadow.cpp", 1],      // Upper bound on BFS ring depth for exact SI chord query
    ["weather/fn/DirectionalOrography.cpp", 2],    // Effective cell chord for Leung & Ghan (1998) directional relief
]);

const transRe =
    /\bstd::(sin|cos|tan|asin|acos|atan|atan2|sinh|cosh|tanh|exp|exp2|expm1|log|log10|log2|log1p|pow|cbrt|hypot|erf|erfc|tgamma|lgamma)[fl]?\b/g;
// Catch grid-named `.level` accesses regardless of local variable name (not water-surface `.level`),
// plus any `->level` or `icoLevel` identifier.
const levelRe = /\b([A-Za-z0-9_]*[Gg]rid|g|mesh|coarse|fine|src|dst|tectonic|synoptic)\.level\b|\bicoLevel\b|->level\b/g;
// Legacy single-level / L5 symbols strictly forbidden across ALL of @simulation/src/.
const legacyGridSymbolRe = /\b(DefaultGridLevel|icoLevel|fromLegacyLevel|EarthL5Reference)\b/g;
const meanSpacingRe = /\bmeanSpacing\b/g;
const includeRe = /^\s*#include\s+"([^/]+)\//;

const adj = new Map(domains.map((d) => [d, new Set()]));
const simFiles = walkCpp(simSrc).sort();

for (const file of simFiles) {
    const rel = posixRel(simSrc, file);
    const domain = rel.split("/")[0];
    const raw = readFileSync(file, "utf8");
    const rawLines = raw.split(/\r?\n/);
    if (rawLines.length > 0 && rawLines[rawLines.length - 1] === "") rawLines.pop();

    if (rawLines.length > 250) {
        failures.push(`Line limit (>250): @simulation/src/${rel} (${rawLines.length} lines)`);
    }

    const code = stripComments(raw);
    const codeLines = code.split(/\r?\n/);

    if (file.endsWith(".hpp") && /\busing\s+namespace\b/.test(code)) {
        failures.push(`Forbidden 'using namespace' in header: @simulation/src/${rel}`);
    }

    let meanSpacingHits = 0;
    for (let i = 0; i < codeLines.length; ++i) {
        const line = codeLines[i];
        const inc = includeRe.exec(line);
        if (inc && domainSet.has(inc[1]) && inc[1] !== domain) {
            adj.get(domain).add(inc[1]);
        }
        for (const m of line.matchAll(transRe)) {
            failures.push(`Forbidden std transcendental ${m[0]}: @simulation/src/${rel}:${i + 1}`);
        }
        for (const m of line.matchAll(legacyGridSymbolRe)) {
            failures.push(`Forbidden legacy grid symbol '${m[0]}': @simulation/src/${rel}:${i + 1}`);
        }
        if (domain !== "grid" && !levelAllowedFiles.has(rel) && !rel.startsWith("planet/fn/Checkpoint")) {
            for (const m of line.matchAll(levelRe)) {
                failures.push(`Forbidden level gate '${m[0]}' in physics domain: @simulation/src/${rel}:${i + 1}`);
            }
        }
        if (domain !== "grid") {
            const hits = [...line.matchAll(meanSpacingRe)];
            meanSpacingHits += hits.length;
        }
    }

    if (domain !== "grid" && meanSpacingHits > 0) {
        const allowed = meanSpacingAllowed.get(rel) ?? 0;
        if (meanSpacingHits > allowed) {
            failures.push(
                `Unapproved meanSpacing usage (${meanSpacingHits} > allowed ${allowed}): @simulation/src/${rel}`,
            );
        }
    }
}

// Tarjan SCC check on domain dependency graph.
let idx = 0;
const indices = new Map();
const lowlink = new Map();
const stack = [];
const onStack = new Set();
const sccs = [];

function strongConnect(v) {
    indices.set(v, idx);
    lowlink.set(v, idx);
    ++idx;
    stack.push(v);
    onStack.add(v);
    for (const w of [...adj.get(v)].sort()) {
        if (!indices.has(w)) {
            strongConnect(w);
            lowlink.set(v, Math.min(lowlink.get(v), lowlink.get(w)));
        } else if (onStack.has(w)) {
            lowlink.set(v, Math.min(lowlink.get(v), indices.get(w)));
        }
    }
    if (lowlink.get(v) === indices.get(v)) {
        const comp = [];
        for (;;) {
            const w = stack.pop();
            onStack.delete(w);
            comp.push(w);
            if (w === v) break;
        }
        if (comp.length > 1) sccs.push(comp);
    }
}
for (const d of domains) if (!indices.has(d)) strongConnect(d);
if (sccs.length > 0) failures.push(`Circular domain dependencies (SCCs): ${JSON.stringify(sccs)}`);

// External encapsulation gate across @engine/src/, @render/src/, and @app/src/.
const externalRoots = ["@engine/src", "@render/src", "@app/src"];
const externalForbiddenPatterns = [
    {re: /\bIcoGrid\b/g, label: "IcoGrid"},
    {re: /\b(makeIcoGrid|cachedIcoGrid)\b/g, label: "IcoGrid constructor/cache"},
    {re: /\bplanet(\.|->)grid\b/g, label: "planet.grid"},
    {re: /\b(locateTriangle\w*|locateCell(Unit)?)\b/g, label: "IcoGrid locator"},
    {re: /\b(DefaultGridLevel|icoLevel|fromLegacyLevel|EarthL5Reference)\b/g, label: "legacy grid/L5 symbol"},
    {re: /#include\s+"planet\/(type\/Planet\.hpp|fn\/PlanetInternal\.hpp|fn\/TransactionalStep\.hpp)"/g, label: "internal Planet header"},
    {
        re: /\bplanet(\.|->)(crust|tectonics|lid|topography|ocean|hydrology|ice|mantle|volcanism|impacts|climate|carbon|state|ledger|grids|landform|riverWater|volcanicDeposits|events|geologyPolicy|faultInjection)\b/g,
        label: "direct internal Planet domain-struct access",
    },
];

let externalChecked = 0;
for (const mod of externalRoots) {
    const modDir = join(repoRoot, mod);
    for (const file of walkCpp(modDir).sort()) {
        ++externalChecked;
        const rel = posixRel(repoRoot, file);
        const codeLines = stripComments(readFileSync(file, "utf8")).split(/\r?\n/);
        for (let i = 0; i < codeLines.length; ++i) {
            for (const rule of externalForbiddenPatterns) {
                for (const m of codeLines[i].matchAll(rule.re)) {
                    failures.push(`External encapsulation breach (${rule.label}: '${m[0]}'): ${rel}:${i + 1}`);
                }
            }
        }
    }
}

if (failures.length > 0) {
    console.error(`[Hygiene] FAILED with ${failures.length} violation(s):`);
    for (const f of failures) console.error(`  - ${f}`);
    process.exit(1);
}

console.log(
    `[Hygiene] PASS (domains=${domains.length}, SCCs=0, simFiles=${simFiles.length} <=250L, externalFiles=${externalChecked}, zero level/transcendental/encapsulation violations)`,
);
