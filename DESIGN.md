# Dashboard Design Specification

This document defines the visual, structural, and technical specifications for standalone interactive HTML5 analytical dashboards.

---

## 1. Visual Hierarchy and Typography Rules

| Design Dimension | Specification | Implementation Standard |
|---|---|---|
| **Typography** | Distinct typographic hierarchy across prose, headers, and tabular values. | Pair a sans-serif UI font stack (`DM Sans`, `system-ui`, `sans-serif`), a serif display heading stack (`Instrument Serif`, `Georgia`, `serif`), and a tabular monospaced font stack (`DejaVu Sans Mono`, `ui-monospace`, `monospace`). |
| **Surfaces and Depth** | Flat, solid surface tokens with clear structural boundaries. | Use solid background tokens and `1px solid` borders (`6px` to `8px` radius) for separation. |
| **Container Layout** | Single-level bento-style grid organization. | Partition panes using flat grid cells and thin `1px` dividers rather than nested card-in-card containers. |
| **Status Indicators** | High-signal state reporting. | Highlight warning, error, or critical states explicitly; render nominal items using standard monospaced or muted tokens. |
| **Background Surfaces** | Uncluttered viewport backgrounds for coordinate views and workspaces. | Reserve gridlines strictly for quantitative chart axes and coordinate plots. |
| **Control Surfaces** | Compact text-labeled action controls and section headers. | Use clear text hierarchy for section titles, select menus, action buttons, and theme controls. |

---

## 2. Runtime Environment and Technical Architecture

* **Self-Contained Execution:** Dashboards execute inside standard browsers and sandboxed webviews using standard HTML5, CSS custom properties, and client-side JavaScript with zero remote CDN scripts or remote web fonts loaded on initial render.
* **Content Security Policy:** Compiled dashboards embed a `<meta http-equiv="Content-Security-Policy">` header locking `default-src 'none'`, build-time `'sha256-...'` script hashing, `font-src 'self' data:`, and an explicit HTTPS `connect-src` allowlist (`search.foldseek.com`, `files.rcsb.org`, `alphafold.ebi.ac.uk`).
* **Dynamic State Updates:** Interface components support incremental state updates, local file loading, and live data refresh without resetting scroll position or active camera state unless a new coordinate model is loaded.
* **Standalone Output (`dashboard.html`):** Build workflows emit a self-contained `dashboard.html` file in the target output directory or project root that can be opened directly from disk or served over local HTTP with defensive security headers (with optional client-side `?sse=1` EventSource subscription when hosted behind an SSE-capable server).
* **Empirical Data Rendering:** Views render computed structural coordinates, alignment metrics, provenance citations, and summary statistics from the active dataset.

---

## 3. Light, Dark, and System Theme Specifications

The dashboard natively supports light mode, high-contrast dark mode, and an automatic system mode that tracks the operating system appearance preference.

* **Three-State Segmented Theme Selector:** The theme switcher in the header workspace action bar is a compact segmented control consisting of three icon-only inline SVG buttons placed side by side (no visible text labels):
  * **Light Mode (`#theme-btn-light`):** Inline SVG sun icon (`title="Light Theme"`, `aria-label="Light Theme"`, `data-theme-mode="light"`).
  * **Dark Mode (`#theme-btn-dark`):** Inline SVG crescent moon icon (`title="Dark Theme"`, `aria-label="Dark Theme"`, `data-theme-mode="dark"`).
  * **System Mode (`#theme-btn-system`):** Inline SVG display monitor icon (`title="System Theme"`, `aria-label="System Theme"`, `data-theme-mode="system"`).
  * The active mode button applies the `active` class and `aria-pressed="true"`, renders icon strokes via `currentColor`, and persists the selected mode (`light`, `dark`, or `system`) in `localStorage`.
* **Cross-Platform System Theme Detection:**
  * **Browser / Webview Layer:** When `system` mode is selected, resolve the active theme via `window.matchMedia('(prefers-color-scheme: dark)')` and register a `'change'` listener so operating system appearance updates propagate immediately.
  * **Host OS Layer (Backend Fallback):** When compiled by a local CLI script, inspect native desktop environment appearance settings (`GTK_THEME`, `COLORFGBG`, `gsettings`, or `kdeglobals`) and embed `system_theme` in the JSON payload as a fallback for restricted webviews.
* **Color Schemes:**
  * **Light Mode:**
    * Background: `#FAFAF9`
    * Cards & Surfaces: `#FFFFFF` (Muted Surface: `#F5F5F4`)
    * Container Borders: `#E7E5E4` (`1px solid`, `6px` to `8px` border-radius)
    * Control Borders: `#78716C` (`>= 4.4:1` contrast against light surfaces)
    * Focus Ring: `#4338CA` (`2px solid`, `2px` offset)
    * Text Primary: `#1C1917`
    * Text Secondary: `#57534E` (`>= 6.9:1` contrast across light surfaces)
  * **Dark Mode:**
    * Background: `#0D0E11`
    * Cards & Surfaces: `#16171D` (Muted Surface: `#1D1F27`)
    * Container Borders: `#292A30` (`1px solid`, `6px` to `8px` border-radius)
    * Control Borders: `#71737E` (`>= 3.4:1` contrast against dark surfaces)
    * Focus Ring: `#818CF8` (`2px solid`, `2px` offset)
    * Text Primary: `#ECE8E2`
    * Text Secondary: `#9A9895` (`>= 5.7:1` contrast across dark surfaces)

---

## 4. Dashboard Layout, Semantics, and Component Rules

* **Top-Level Landmarks:** Organize pages with a keyboard-focusable skip link (`#main-content`) followed by top-level sibling `<header>`, `<nav>`, `<main>`, and `<footer>` landmarks and a strict single-`h1` heading hierarchy (`h1` -> `h2` -> `h3`).
* **Keyboard Operability and Focus Management:** All interactive controls, alignment tracks, table rows, sortable headers, scatter points, residue sequence characters, 1D profile tracks, and the software 3D viewport support keyboard focus and activation. Confirmation dialogs trap focus within the dialog and restore focus to the triggering element on close.
* **Non-Color State Identifiers:** Pair color roles with explicit monospaced text tags (`[VALID]`, `[LOW]`, `[HI]`, `[TW]`, `[MT]`, `[LO]`, `[ACTIVE]`, `[ASC]`, `[DESC]`, `[ON]`, `[OK]`, `[ERROR]`) and typographic secondary-structure cues (underlined helices, bold strands).
* **Tables:** Render numerical and tabular records in a monospaced font (`DejaVu Sans Mono`, `ui-monospace`, or `monospace`) with `font-variant-numeric: tabular-nums` and `1px` horizontal row dividers.
* **3D and Quantitative Visualizations:**
  * Render interactive 3D molecular coordinates offline by default using the deterministic Blinn-Phong software 3D projection engine, activating WebGL (`3Dmol.js`) automatically if a local bundle is present.
  * Use clear component titles such as `Structural Data Diagram` and `Homology Landscape`.
  * Keep coordinate projection and bond calculations deterministic for responsive rotation, zoom, keyboard navigation, and residue inspection.

---

## 5. Data Visualization Color Palette

Container surfaces remain neutral while quantitative charts, alignment tracks, and 3D molecular views apply a five-role semantic color palette paired with theme-adapted high-contrast text tokens (`>= 4.6:1` against all light and dark surfaces):

### Semantic Color Tokens

| Color Role | Graphic Hex | Light Text Hex | Dark Text Hex | Visual Application |
|---|---|---|---|---|
| **Primary Teal** | `#0D9488` | `#0F766E` | `#2DD4BF` | Primary data series, baseline coverage depth, alpha-helices, high-identity homologs, active links. |
| **Secondary Amber** | `#D97706` | `#B45309` | `#F59E0B` | Secondary data series, coil/loop regions, partial or local motif matches. |
| **Comparison Indigo** | `#4F46E5` | `#4338CA` | `#818CF8` | Comparison series, beta-sheets, remote twilight-zone structural homologs, primary action buttons. |
| **Validated Emerald** | `#059669` | `#047857` | `#34D399` | High-probability fold validation (`Prob >= 0.90`) and upper confidence bounds. |
| **Alert Rose** | `#E11D48` | `#BE123C` | `#FB7185` | Low-confidence hits (`Prob < 0.50`), active residue selection anchors, and error states. |

### Visualization Guidelines

* **Continuous Scales:** Transition across `#0D9488`, `#4F46E5`, `#D97706`, and `#E11D48` (or `#059669` for confidence metrics) so residue and significance gradients remain distinct in both themes.
* **Molecular Representations:** Support secondary-structure ribbons, covalent sidechain sticks, spacefill spheres, and translucent molecular surfaces colored by sequence spectrum, secondary structure, B-factor / pLDDT, alignment depth, or chain.
* **Chart Backgrounds and Gridlines:** Keep SVG plot backgrounds transparent so they inherit the active light or dark surface token, using `#E7E5E4` in light mode and `#292A30` in dark mode for axis gridlines.

---

## 6. Verification Checklist

1. Does the build emit a self-contained `dashboard.html` file with zero automatic third-party network requests on initial render?
2. Does the theme control provide `#theme-btn-light`, `#theme-btn-dark`, and `#theme-btn-system` with real-time OS preference tracking?
3. Do Light Mode and Dark Mode apply the exact background, surface, control border, focus ring, and text contrast tokens defined in Sections 3 and 5?
4. Do all 2D SVG charts, alignment tracks, and 3D molecular views apply the semantic palette from Section 5 alongside non-color text state tags and keyboard controls?
5. Does the dashboard display empirical structure coordinates, alignment statistics, on-demand `.pdb` / `.cif` inspection tables, transfer confirmation dialogs, and provenance citations?