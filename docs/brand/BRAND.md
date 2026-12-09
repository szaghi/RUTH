# RUTH · Aze · Akane 茜

Two rice paddies, the ridge between them (aze 畦), and water crossing the ridge in madder (akane 茜): the Riemann
problem as a field. The paddies are the two states, their water at two levels (the left one higher, as in a dam
break); the ridge is the face; the water that crosses it is the flux. The carved R seal in madder, lower right; the
Sumi family's AMR ground underneath, sumi-dashed, refined to its finest where the water crosses the ridge. RUTH's
identity in the Sumi family (ADAM, SETH, SELAH, GIDEON): the washi light ground, the family's silver-ink dark ground,
and madder in place of SETH's moegi or GIDEON's gold. Chosen by the owner on 2026-11-30 (plan #1, decision D7).

This directory is the source of record. It is not part of the site (`srcExclude: brand/**`).

| File | What |
|---|---|
| `tokens.json` | every colour with its contrast on its ground, the fonts, the AMR levels |
| `generator/` | the Python that draws every stroke: `bundle.py` writes the marks, the favicons, the feature icons, the theme and the tokens |

## Tokens

| Token | Light · washi | Dark · silver ink |
|---|---|---|
| ground | `#f3ede1` | `#0e1116` |
| ink | `#1d1b18` (14.7:1) | `#e8ecf0` (15.9:1) |
| muted | `#5f5a52` (5.9:1) | `#a9b1bb` (8.7:1) |
| mesh | `#6f6a62` | `#8b949e` |
| accent, madder (fills: the water, the seal, buttons) | `#b7282e` (5.4:1) | `#ff8a7a` (8.3:1) |
| links | `#a6242a` (6.2:1) | `#ff9c8e` (9.4:1) |
| text on the madder button | `#ffffff` (6.3:1) | `#1a0b09` (8.4:1) |

The accents are not typed by hand: `bundle.py` fits madder (`#b7282e` on washi, `#ff8a7a` at night) to the family's
targets with `pal.py` (fills at least 4.8:1 and links at least 5.5:1 on washi, 7.0:1 and 8.0:1 at night), as GIDEON's
palettes were fitted. Fonts: the family's `docs/.vitepress/theme/fonts.css` (since 2026-12-06): IBM Plex Sans 560, tracking -0.025em
(the name and the headings), IBM Plex Sans (text), IBM Plex Mono (code), self-hosted; before, Shippori Mincho 800,
Inter and JetBrains Mono.

## Where it is used

| Asset (`docs/public/`) | Used by |
|---|---|
| `logo.svg`, `logo-dark.svg` | the landing hero (`docs/index.md`), the README |
| `logo-nav.svg`, `logo-nav-dark.svg` | the navbar (`config.mts`, `themeConfig.logo`) |
| `favicon.svg`, `favicon-dark.svg`, `favicon-16.png`, `favicon-32.png`, `apple-touch-icon.png` | `config.mts`, `head` |
| `icons/<name>.svg`, `icons/<name>-dark.svg` (`exact`, `bitwise`, `loops`, `layers`, `scheme`, `cpu-gpu`) | the landing features (`docs/index.md`) |

The theme is `docs/.vitepress/theme/custom.css` and `index.ts`, both written by the generator.

## Rules

- `logo.svg` on light grounds and `logo-dark.svg` on dark ones, never the reverse.
- Below 48 px the navbar and favicon variants (the ridge and the water only); the full mark loses its ground.
- No gradients, glows or shadows behind the marks (`--vp-home-hero-image-background-image: none`).
- The SVGs are generated geometry: do not edit their paths; change the generator and rerun it.

## Regenerate

```bash
cd docs/brand/generator
python3 bundle.py        # needs numpy, and rsvg-convert (librsvg) or inkscape for the PNG favicons
```

It writes `out/ruth-identity/` (ignored; `RUTH_BRAND_OUT` moves it): copy what changed into `docs/public/` (and
`docs/public/icons/`), `docs/.vitepress/theme/` and `docs/brand/tokens.json`. Rerun as committed, it reproduces
every SVG of `docs/public`, the theme and the tokens byte for byte; the PNGs depend on the rasteriser. `brush.py`
and `pal.py` are the family's, copied from GIDEON's generator unchanged; `marks.py` draws RUTH's mark with GIDEON's
AMR ground and seal construction; `icons.py` draws the six feature icons (24×24, ink, madder and mesh) with GIDEON's
icon construction.
