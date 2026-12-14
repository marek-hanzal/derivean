R"refinement(<!doctype html>
<html lang="cs">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="icon" href="data:,">
<title>Kde fyzika potřebuje detail · DeRivean</title>
<style>
:root {
  color-scheme: light;
  --paper: #f5f4ed;
  --card: #fffef9;
  --ink: #132d29;
  --muted: #495e58;
  --line: #d7dcd1;
  --accent: #006451;
  --detail: #caeed8;
  --orange: #a84520;
  --unknown: #684992;
  --title: Georgia, "Times New Roman", serif;
  font-family: system-ui, -apple-system, sans-serif;
  color: var(--ink);
  background: var(--paper);
  scroll-padding-top: 20px;
}
* { box-sizing: border-box; }
body { margin: 0; }
a { color: inherit; }
:focus-visible { outline: 3px solid var(--orange); outline-offset: 4px; }
.frame { width: min(1200px, calc(100% - 72px)); margin-inline: auto; }
.top { background: var(--ink); color: #fbfcf4; }
.top-inner, nav { display: flex; justify-content: space-between; align-items: center; gap: 24px; }
.top-inner { min-height: 55px; }
.top a { text-decoration: none; }
.top a:hover { text-decoration: underline; }
.brand { font-size: 15px; font-weight: 720; letter-spacing: .01em; }
.brand span { display: inline-block; margin-left: 9px; color: #bbe4cc; font-size: .79em; }
nav { font-size: .84rem; }
.intro {
  display: grid;
  grid-template-columns: minmax(0, 1fr) minmax(240px, 325px);
  align-items: end;
  gap: 36px;
  padding: 37px 0 25px;
  border-bottom: 1px solid var(--line);
}
h1, h2 { font-family: var(--title); font-weight: 500; margin: 0; letter-spacing: -.05em; }
h1 { font-size: clamp(2.6rem, 5.2vw, 5rem); line-height: .96; }
h2 { font-size: clamp(1.95rem, 3.2vw, 3.1rem); line-height: 1.03; }
p { color: var(--muted); line-height: 1.55; }
.intro p { margin: 16px 0 0; font-size: .99rem; max-width: 35rem; }
.controls {
  display: grid;
  grid-template-columns: 1fr 100px;
  align-items: center;
  gap: 10px 12px;
  background: var(--card);
  border: 1px solid var(--line);
  border-radius: 12px;
  padding: 14px;
}
label { padding-left: 5px; font-size: .88rem; font-weight: 660; }
label span { color: var(--muted); font-weight: 450; margin-left: 3px; white-space: nowrap; }
select {
  background: #e8eee1;
  border: 1px solid #bec9bb;
  border-radius: 7px;
  color: var(--ink);
  font: inherit;
  font-size: .88rem;
  font-variant-numeric: tabular-nums;
  min-height: 38px;
  padding: 4px 10px;
}
.legend { display: flex; flex-wrap: wrap; align-items: center; gap: 8px 22px; padding: 14px 0; font-size: .82rem; }
.legend span { display: inline-flex; gap: 9px; align-items: center; }
.legend i { display: inline-block; width: 18px; }
.legend-observation::after { display: block; content: ""; height: 7px; width: 7px; margin: auto;
  border-radius: 50%; background: var(--ink); }
.legend-reference { border-bottom: 3px solid var(--orange); }
.legend-approximation { border-bottom: 2px solid var(--accent); }
.legend-detail { height: 11px; border-radius: 2px; background: var(--detail); border: 1px solid #6da78b; }
.panels { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 12px; }
.panel {
  display: flex;
  flex-direction: column;
  min-width: 0;
  background: var(--card);
  border: 1px solid var(--line);
  border-radius: 14px;
  padding: 16px;
}
.panel[data-case="peak"] { border-color: #77aa91; }
.panel-heading { display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 7px; }
.panel h3 { margin: 0; font-size: 1.01rem; }
.decision { border-radius: 5px; padding: 4px 7px; font-size: .73rem; font-weight: 700; }
.decision[data-outcome="keep"] { color: var(--ink); background: #e7ecdf; }
.decision[data-outcome="refine"] { color: #004838; background: var(--detail); }
.decision[data-outcome="unknown"] { color: #57377d; background: #eee5f8; }
figure { margin: 5px 0; }
canvas { display: block; width: 100%; height: 156px; }
.panel .reason { margin: 7px 0 0; font-size: .88rem; }
.evidence {
  margin: auto 0 0;
  padding-top: 10px;
  font-weight: 660;
  font-size: .81rem;
  font-variant-numeric: tabular-nums;
}
.section { margin-top: 35px; border-top: 1px solid var(--line); padding-top: 23px; }
.section-heading { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: baseline; gap: 8px 24px; }
.section-heading p { max-width: 30rem; margin: 0; font-size: .92rem; }
.table-scroll { overflow-x: auto; margin-top: 16px; }
table { background: var(--card); border: 1px solid var(--line); width: 100%; border-spacing: 0; border-radius: 10px; }
th, td { padding: .8em .9em; text-align: right; white-space: nowrap; font-size: .85rem; }
th:first-child { text-align: left; }
thead { color: var(--muted); }
tbody :is(th, td) { border-top: 1px solid var(--line); }
td { font-variant-numeric: tabular-nums; }
tbody tr:first-child { background: #edf5e9; }
.note { font-size: .82rem; margin: 8px 0; }
.retention, .load-layout {
  margin-top: 14px;
  background: var(--card);
  border: 1px solid var(--line);
  border-radius: 12px;
  padding: 16px;
}
.retention { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 290px), 1fr)); gap: 14px; }
.retention h3, .load-results h3 { margin: 0 0 7px; font-size: 1rem; }
.retention p { margin: 0; font-size: .9rem; }
.load-layout { display: grid; grid-template-columns: 1.2fr 1fr; align-items: center; gap: 18px; }
.load-diagram canvas { height: 145px; }
.load-results dl { margin: 0; }
.load-results dl div { display: flex; justify-content: space-between; align-items: baseline; gap: 10px; padding: 5px 0; }
.load-results dt { color: var(--muted); }
.load-results dd { margin: 0; font-weight: 700; text-align: right; }
.load-results p { margin: 6px 0 0; font-size: .88rem; }
.footer { padding: 22px 0; margin-top: 22px; color: var(--muted); font-size: .8rem; }
.visually-hidden {
  position: absolute;
  width: 1px;
  height: 1px;
  overflow: hidden;
  clip-path: inset(50%);
  white-space: nowrap;
}
@media (max-width: 850px) {
  .frame { width: calc(100% - 40px); }
  .panels { gap: 8px; }
  .panel { padding: 11px; }
}
@media (max-width: 650px) {
  .intro, .panels, .load-layout { grid-template-columns: 1fr; }
  .intro { padding-top: 25px; gap: 15px; }
  .top-inner, nav { gap: 12px; }
  .panel { padding: 14px; }
}
</style>
)refinement"
