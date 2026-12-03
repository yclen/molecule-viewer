# Molecule Viewer

A 3D molecule viewer that shows where excited states live and how they move: singlets and triplets glow on the
atoms that carry them, and short scripts simulate absorption, intersystem crossing, triplet hopping, annihilation and
emission.

**Open it: [yclen.github.io/molecule-viewer](https://yclen.github.io/molecule-viewer/)**. Everything runs in your
browser, with nothing to install.

![The Molecule Viewer showing the GFP chromophore, with the example tabs on the left](docs/images/viewer.png)

## What it does

- **Drag to rotate, scroll to zoom.** Open your own `.xyz` file with **Open file…**, or drop one on the page.
  Bonds are worked out from the distances between atoms.
- **Excited states.** Each chromophore can glow in its singlet (S₁) or triplet (T₁) state. The glow sits where the
  excitation really is, from a Hückel calculation on the 3D structure.
- **Simulate mode.** A short JavaScript script switches states on and off over time, with sliders for every rate.
  Presets include a random walk, random sensitizer excitation, and a self-healing dye with its triplet quencher.
- **Over 100 built-in examples in tabs:** sized-on-the-fly molecular wires, self-healing dyes, interesting
  photophysics (FRET, light harvesting, LOV2, GCaMP…), xanthene and cyanine dyes, fluorescent proteins and
  voltage indicators (GFP, HaloTag, Voltron), TTA upconversion and TADF molecules, and libraries of sensitizers
  and emitters from recent reviews. Each geometry is built and checked by the scripts in [`tools/`](tools/).
- **Measure** distances, angles and dihedrals by clicking atoms.

The full guide is in [docs/viewer.md](docs/viewer.md): every control and script function, and where each example
comes from.

## Locked parts 🔒

This is the public version of a larger project. **TTA Flora 4**, a triplet–triplet annihilation upconversion
molecule from unpublished work, is listed in the Triplet molecules tab but locked, and so are the two tools built
around it: the **Pulse experiment** (a live, time-resolved photon-counting simulation) and the **Intensity sweep**
(upconversion yield against laser power). Their tabs show what they do; their code and data aren't included here.

## Run it yourself

The built site is plain static files. To work on it:

```
npm install
npm run dev        # live-reloading development server
npm run build      # writes the site to dist/
```

Or double-click `Launch.bat` (Windows) / `Launch.command` (Mac) to open your build, or the online version.

## Layout

```
index.html           the page
src/                 the viewer: rendering, bonds, excited states, glow, scripted simulations
samples/             the built-in examples (.xyz files, parametric objects, preset scripts)
tools/               scripts that build and check the example geometries (Python + RDKit)
docs/                the viewer guide and geometry reports
```

## License

MIT. See [LICENSE](LICENSE).
