import { withMermaid } from 'vitepress-plugin-mermaid'

export default withMermaid({
  title: 'RUTH',
  description: 'Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: exact and approximate Riemann solvers for HPC',
  base: '/RUTH/',
  srcExclude: ['ford.md'],
  head: [
    // the theme-aware figures of the verification pages: <img class="light-only"> / <img class="dark-only">
    ['style', {}, '.dark-only{display:none}.dark .dark-only{display:block}.dark .light-only{display:none}'],
  ],

  markdown: {
    math: true,
    languages: ['fortran-free-form', 'fortran-fixed-form'],
    languageAlias: {
      fortran: 'fortran-free-form',
      f90: 'fortran-free-form',
      f03: 'fortran-free-form',
      f08: 'fortran-free-form',
    },
  },

  themeConfig: {
    nav: [
      { text: 'Home',   link: '/' },
      { text: 'Guide',  link: '/guide/' },
      { text: 'GitHub', link: 'https://github.com/szaghi/RUTH' },
    ],

    // Add your guide pages here.
    sidebar: [
        {
          text: 'Introduction',
          items: [
            { text: 'About',        link: '/guide/' },
            { text: 'Installation', link: '/guide/installation' },
            { text: 'Quick Start',  link: '/guide/quickstart' },
            { text: 'Conventions',  link: '/guide/conventions' },
            { text: 'Sources',      link: '/guide/sources' },
          ],
        },
        {
          text: 'Reference',
          items: [
            { text: 'Euler system', link: '/reference/euler' },
            { text: 'Exact solver', link: '/reference/exact' },
            { text: 'Wave speeds',  link: '/reference/speeds' },
            { text: 'LLF, HLL, HLLC', link: '/reference/hll' },
            { text: 'Performance',  link: '/reference/performance' },
          ],
        },
        {
          text: 'Cookbook',
          items: [
            { text: 'Choosing the solver at run time', link: '/cookbook/run-time-solver' },
          ],
        },
        {
          text: 'Verification',
          items: [
            { text: "ADAM's kernels, frozen", link: '/verification/adam' },
            { text: 'The exact solver',       link: '/verification/exact' },
            { text: 'Euler 1D',               link: '/verification/euler1d' },
            { text: 'Euler 2D',               link: '/verification/euler2d' },
            { text: 'Host against device',    link: '/verification/device' },
            { text: 'Golden values',          link: '/verification/golden' },
            { text: 'Mutation testing',       link: '/verification/mutation' },
          ],
        },
        {
          text: 'Project',
          items: [
            { text: 'Contributing', link: '/guide/contributing' },
            { text: 'Changelog',    link: '/guide/changelog' },
          ],
        },
    ],

    socialLinks: [
      { icon: 'github', link: 'https://github.com/szaghi/RUTH' },
    ],

    search: {
      provider: 'local',
    },

    footer: {
      message: 'Released under the <a href="http://www.gnu.org/licenses/gpl-3.0.html">GPL v3 License</a>.',
      copyright: 'Copyright © 2026 Stefano Zaghi',
    },
  },

  mermaid: {},

  vite: {
    // Build with an explicit modern JS target so the docs compile regardless of
    // which mermaid/vitepress/esbuild versions npm resolves. Vite's default
    // es2020 target forces esbuild to down-level modern syntax (e.g. the
    // destructuring mermaid 11.16+ emits), which it refuses to do and the build
    // dies. es2022 needs no lowering and is within VitePress's browser floor.
    build: {
      target: 'es2022',
    },
  },
})
