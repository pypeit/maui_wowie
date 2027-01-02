# Sky model for the Maui Wowie

## Goals

We now with to develop a sky model for Keck observations *without* the Maui Wowie signal.
We will do so for various spectrographs:

- Keck HIRES
- Keck LRIS
- Keck DEIMOS
- Keck ESI

Our goal is to save to disk a series of sky spectra for each spectrograph.
The data need not be flux calibrated.
We will primarily use it to distinguish Earth sky emission from the Maui Wowie signal.

## Context

### Maui Wowie signal

See the `explore_hires.md` prompt for more information on the Maui Wowie signal.

### Data for development

The PypeIt Development Suite contains raw data for all of the main Keck spectrographs for searching for the Maui Wowie signal.  It is located in 
`Projects/PypeIt/PypeIt-development-suite/`
You may need to reduce most of the Keck data with PypeIt to get the sky spectra.
You can use calls to the `pypeit_test` script in the main folder.

### Archived Sky spectra

The PypeIt package contains a number of archived sky spectra.  These are located in the `pypeit/pypeit/data/sky_spec` folder.  That includes sky spectra from the LRIS spectrograph and also
a high-resolution sky spectrum from Paranal: `paranal_sky.fits`.

## Data

Place any data that you download into the `/Users/xavier/Astronomy/data/MauiWowie/HIRES` folder
Make sub-folders for each individual target.  Name by date and object name.

## Code

If you write code for any of the analysis (likely), use Python and 
put the files in `maui_wowie/sky_model/`.

Follow the guidelines described in `Projects/PypeIt/PypeIt/AGENTS.md`.
Also:
- Use inline comments to explain the code.
- Place imports at the top of modules
- Include detailed doc strings

Use the `conda` environment `pypeit14` when you need to run any code
or install packages.

## Prompts

### Prep

1. Read the files given in the Context section above.
Then discuss with me the goals of the project and how 
we should achieve them.
Post comments and questions in the Q&A/Prep section below.
Use Fable.  Log your work in Logs.

2. I have read your comments and questions in the Q&A/Prep section below.
See my answers to your questions.  Then continue the discussion.
Use Fable.  Log your work in Logs.

3. I have read your next round of comments and questions in the Q&A/Prep section below.
See my answers to your questions.  Then continue the discussion as needed.
When we are done, you will write a set of prompts to execute the reductions
and perform the analysis.
Use Fable.  Log your work in Logs.

### Reduce

The reductions to run, as agreed in Q&A/Prep.  All `pypeit_test` output
goes to the usual `PypeIt-development-suite/REDUX_OUT` folder.  Restrict
all work to setups that cover part of 5000-7500 Ang.  Skip LRIS blue and
the HIRES UV setups.  If you have questions, put them in a `Q&A/Reduce`
section.  Log your work in `Logs/Reduce`.

1. Build an inventory of the dev-suite data we will use.  Write
`maui_wowie/sky_model/inventory.py` to read the raw headers of
`keck_hires`, `keck_hires_orig`, `keck_esi`, `keck_lris_red`,
`keck_lris_red_orig`, `keck_lris_red_mark4` and `keck_deimos` and make
a table with one row per on-sky object frame: spectrograph, setup
folder, file, target, UT date and time, exposure time, airmass, binning,
slit or mask, and whether `pypeit_test` supports the setup (from
`test_scripts/setups.py`).  Identify object frames by frame type, not by
exposure time.  Save the table in
`/Users/xavier/Astronomy/data/MauiWowie/sky_model/`.  Report the number
of object frames of 250 s or more and the number of nights per setup.
Do not reduce anything yet.
Use Opus 5.6.  Log your work in Logs.

2. Reduce the HIRES data.  Write `maui_wowie/sky_model/run_devsuite.py`,
a script that calls `pypeit_test reduce` in the `pypeit14` environment
for a given instrument and list of setups, so that every reduction can
be repeated.  Use it to reduce the 11 red `keck_hires` setups and the
two red `keck_hires_orig` setups (`red97` and `red`).  Use up to 4
threads.  Report, per setup: whether it completed, the run time, the
orders reduced and the wavelength range covered (from the `spec1d`
files), and which setups have no coverage in 5000-7500 Ang.  Do not
change PypeIt or the dev suite to get past a failure; report it instead.
Use Opus 5.6.  Log your work in Logs.

3. Reduce the ESI data: `1arc_1x1`, `50arc_1x1` and `75arc_1x1` (8 science
frames on 3 nights).  Skip `Ech_1x1`, which has only standard stars.
These folders are not supported by `pypeit_test`, so write
`maui_wowie/sky_model/run_esi.py` to run `pypeit_setup` and `run_pypeit`,
with the output in `REDUX_OUT/keck_esi/<setup>` to match the dev-suite
layout.  Leave out the standard stars.  Report as in prompt #2.  The
`50arc_1x1` targets are Wolf-Rayet stars; check that the sky is not
contaminated by the star.
Use Opus 5.6.  Log your work in Logs.

4. Reduce the LRIS red data for all three detectors (`keck_lris_red`,
`keck_lris_red_orig`, `keck_lris_red_mark4`) with `run_devsuite.py`.
Use the inventory and the grating and central wavelength to skip setups
that cannot reach below 7500 Ang, and say which ones you skipped.  Also
skip the setups without a science frame.  Then run `--extra` for the
setups with unused science frames (`multi_400_8500_d560`,
`multi_600_5000_d560`, and `long_400_8500_d560` of the original and mark4
detectors).  `--extra` has only been used for HIRES so far: check that
it copies the PypeIt file and matches the configurations correctly before
you run it.  Report as in prompt #2, with the wavelength range of each
slit.
Use Opus 5.6.  Log your work in Logs.

5. Reduce the DEIMOS data with `run_devsuite.py`: `1200G_M_7750`,
`1200G_M_5500`, `830G_L_8100`, `830G_LVM_8400`, `830G_M_8100_26`,
`830G_M_8500`, `830G_M_9000_dither`, `600ZD_M_6500` and `600ZD_tilted`.
Then run `--extra` for those with unused science frames (`1200G_M_5500`,
`830G_L_8100`, `830G_M_8100_26`, `600ZD_M_6500` and `600ZD_tilted`).
Check the free disk space first and report the size of the output.
Use 2 threads unless memory allows more.  Report as in prompt #2, and
list which detectors were reduced: most of the dev-suite PypeIt files
reduce only one detector or mosaic pair.
Use Opus 5.6.  Log your work in Logs.

### Sky models

The analysis, as agreed in Q&A/Prep, Q&A/Reduce and Q&A/Figures.  Sky
spectra are in vacuum wavelengths in the observatory frame (no
heliocentric correction), in counts per second, not flux calibrated.
Products go in
`/Users/xavier/Astronomy/data/MauiWowie/sky_model/<spectrograph>/`.
Code goes in `maui_wowie/sky_model/`, plotting scripts in
`maui_wowie/plots/`.  If you have questions, put them in a
`Q&A/Sky models` section.  Log your work in `Logs/Sky models`.

What we know about the Maui Wowie signal, which applies to every prompt
below:

- It is in 23 of the 27 dev-suite HIRES exposures that cover 6703 Ang, on
  7 of 8 nights, at about 6695-6713 Ang.  On 1997-05-09 it is at 6714-6743
  Ang.  `HS1700+6416` (2005-07-02) has nothing at 6695-6713 Ang, but its
  first three exposures have one faint line at 6726.5 Ang that must be
  masked too; only the fourth (09:23 UT) is clean.  The comb was not found
  elsewhere in 5000-7500 Ang.  See
  `plots/pypeit_dev_hires_maui.py`, `sky_model/search_comb.py` and its
  table `keck_hires/comb_search.ecsv`.
- A median over exposures does **not** remove it.  It must be masked in
  each exposure before combining.
- Where too few exposures are left after masking, the HIRES model comes
  from `HS1700` and is flagged as poorly constrained, because the bright
  continuum of `HS1700` hides faint airglow.
- The Paranal atlas has instrumental ghosts, broad bumps that are not
  airglow, e.g., at 6690-6692 Ang; use `find_ghosts` of `extract.py` to
  leave them out.  Its resolution (0.18 Ang at 6700 Ang) is lower than that
  of most HIRES setups, so it can only be smoothed to match the others.
- Lines that Paranal lacks but that are not the signal stay in the
  models, flagged: Ne I 7034.35 Ang (varies between exposures) and
  Hg I 5462.27 Ang.

When a setup is in both `REDUX_EXTRA` and `REDUX_OUT`, use `REDUX_EXTRA`
only; it holds all of the exposures.

1. Write the extraction code and test it on two HIRES setups:
`HS1700+6416` (no signal) and `J0100+2802_H237Hr` ECH -0.91 (strong
signal).  Create `maui_wowie/sky_model/extract.py`.  Move the functions
that are needed from `plots/pypeit_dev_hires_maui.py` and
`sky_model/search_comb.py` (`find_exposures`, `rectify`, `wave_offset`,
...) into it, have those two scripts import them from there, and check
that their output does not change.  For each `spec2d` file and each
order, take the pixels that are unmasked and away from the detected
objects, and bin them in wavelength.  Record two spectra: PypeIt's sky
model, and the data themselves (science image minus the object model).
In addition:
    - The `spec2d` wavelengths carry the heliocentric correction; divide
      by `VEL_CORR`.
    - Measure the wavelength offset of each order from the airglow lines
      of Paranal, record it, and correct for it when it is significant
      (`J0306+1853` ECH -0.86 is off by -0.25 to -0.3 Ang in nearly every
      order).
    - Mask the wavelengths where less than 30% of the slit has good data;
      unmasked bad pixels next to the detector gaps give huge false
      lines.
    - Handle orders without an object model (`J0306` ECH -0.86, order
      53), and use the data where the PypeIt sky fit failed (see
      Logs/Reduce, prompt #2).
Save one FITS file per exposure with the spectra of every order, a noise
estimate, a mask, and the metadata (UT date and time, exposure time,
airmass, pointing, setup).  Then make a figure of order 53 at 6690-6750
Ang for every exposure of the two setups, with the Paranal spectrum
(`paranal_sky.fits`, vacuum) convolved to the HIRES resolution and
scaled for comparison.  Stop there so that I can judge the result.
Use Opus 5.6.  Log your work in Logs.

2. Mask the signal and stitch the HIRES orders.  First add
`maui_wowie/sky_model/signal_mask.py`.  In each exposure, mask every line
at 6690-6745 Ang that is not airglow, out to where it meets the
continuum (at least 0.4 Ang on each side; the brightest lines have a blue
tail longer than 1 Ang).  Do not mask the airglow lines at 6706.0 and
6706.6 Ang unless a signal line overlaps them.  Keep this mask separate
from the bad-pixel mask, so that the signal can be recovered, and make a
figure of the masks for me to check.  Then add
`maui_wowie/sky_model/stitch.py`.  Divide each order by the blaze from
the flat-field model, convert to counts per second per Angstrom, trim the
outer 10% of each order, resample onto one wavelength grid and average in
the overlaps.  Carry both masks through.  Mask wavelengths with no
coverage (never NaN).  Keep 5000-7500 Ang.  Run it for every reduced HIRES
science exposure, old and new detector, and save one stitched spectrum
per exposure.  Make a figure for one exposure showing the stitched
spectrum over the full range.  Tell me where the blaze division fails
(e.g., orders that were not flat-fielded), and which exposures lose the
range of the signal to the 10% trim.
Use Opus 5.6.  Log your work in Logs.

3. Build the HIRES sky models.  Add `maui_wowie/sky_model/combine.py`.
Start from the files in `keck_hires/stitched/` (see Logs/Sky models, prompt
#2).  Leave out the bins with `SIGNAL` set, and use `MASK` = 2 (outer 10% of
an order) only where no exposure has `MASK` = 0.  The bins are 0.03 to 0.05
Ang wide, depending on the setup, so put the exposures on one grid first.
Do not use the four exposures of 1997-05-09 in the models.
Make two kinds of model:
    - One per setup, at its native resolution.  Scale the stitched
      spectra by exposure time only and take the median over the
      exposures that are not masked.
    - One combined model from all of the mosaic exposures (8 nights),
      after smoothing them to a common resolution.  Report whether the
      three original-detector exposures (which stop near 6000 Ang) can be
      added.  The continuum differs between exposures, so match the
      continua before combining, and do not let the setups with the most
      exposures dominate.
Save the 16th and 84th percentiles and the number of exposures and nights
per pixel.  Where fewer than three exposures are unmasked because of the
signal, fill in the lines above the continuum of `HS1700`, at the
resolution of the model and on the continuum of the model, and flag those
pixels as poorly constrained.  Save the flags in the file.  Measure the
resolution of each setup from the arc-line widths and record it.  Save
one FITS file per model, with `FLUX` and `WAVELENGTH` extensions like the
PypeIt archive files plus the extra arrays, and the Paranal spectrum
convolved to that resolution.  Then test the models against the Maui
Wowie signal: plot them at 6690-6750 Ang with Paranal, the four May 09
Q1645+5520 exposures and one dev-suite exposure with a strong signal, and
run the line and comb search of `search_comb.py` on each model.  Report
any line at 6690-6745 Ang that is not in Paranal.
Use Opus 5.6.  Log your work in Logs.

4. Repeat prompts #1-#3 for ESI with the same code, extended as needed.
Read Logs/Reduce, prompt #3 first: the signal is already seen in six of the
eight exposures, at 6716-6724 Ang; the 0.5 arcsec slit partly resolves the
comb; and the exposures of the Wolf-Rayet stars have nebular lines and, for
WR 104 and WR 125, light of the star in the sky.
One model per slit width; there are only 2 or 3 exposures of one night
for each, so a median rejects little.  First look for the signal in each
exposure: ESI does not resolve the 1.33 Ang comb, so compare 6690-6745
Ang with the combined HIRES model convolved to the ESI resolution, and
report any excess.  Mask the excess in the exposures that show it.  Where
nothing is left, fill in from the convolved HIRES model and flag the
pixels.  Report for each setup how many exposures and nights went into
the model, and flag any model built from fewer than three exposures.
Use Opus 5.6.  Log your work in Logs.

5. Extend the code to the multi-slit spectrographs and build the sky
models for LRIS red (all three detectors).  There is no stitching:
within an exposure, put the sky spectra of all slits on one wavelength
grid and take the median, masking wavelengths that no slit covers.
One model per setup (grating, central wavelength, dichroic, binning,
slit width), at the native resolution, with the measured resolution
recorded.  Look for the signal, mask it and fill in as in prompt #4; it is
one blended feature here.  If it fills every slit, the median over slits
will not remove it.  Most setups have a single exposure, so list those.
Compare the `long_600_7500_d560` model with the archived
`sky_LRISr_600_7500_5460_7950.fits` as a check, and look for the signal
in that archived spectrum too.
Notes from prompt #4: `sky_model/excess.py` compares a spectrum with the
HIRES model at its resolution and masks the excess; its scale needs OH
lines on both sides of the signal.  The settings of each spectrograph are in
`SPECTROGRAPHS` in `extract.py`.  Diffuse [S II] at 6718 and 6732 Ang can look
like the signal at this resolution.
Notes from Reduce prompt #4 (see its log): use `REDUX_EXTRA` instead of
`REDUX_OUT` for the four setups that are in both.  Some wavelengths are off by
more than the 0.6 Ang that the extraction allows: about 22.6 Ang in
`long_1200_7500_d560`, 3 Ang in `long_400_8500_longread`, and 3 to 5 Ang in
`long_300_5000`.  Leave out the two twilight exposures, and the slits of
`multi_400_8500_d560` listed there.
Use Opus 5.6.  Log your work in Logs.

6. Build the sky models for DEIMOS, one per setup, with the code from
prompt #5, including the search for the signal.  Where both detectors of
a mosaic pair were reduced, make the blue and red halves of a slit one
spectrum; `1200G_M_5500` has only one half.
Notes from prompt #5: the code is `sky_model/multislit.py`.  For DEIMOS it
needs an entry in `SPECTROGRAPHS` (`extract.py`), the dispersions for
`wave_step`, slit widths, and a step that joins the two halves of a slit;
`combine_lris` in `combine.py` can be reused.  Expect the signal in every
slit, with a strength that depends on the position of the slit.
Notes from Reduce prompt #5 (see its log): use `REDUX_EXTRA` instead of
`REDUX_OUT` for the six setups that are in both; for `830G_M_9000_dither` this
is essential, as the other version has no sky.  `600ZD_M_6500` and
`830G_M_8500` show no signal, so they need no fill at 6700 Ang.  Leave out
slits 977 and 1825 of `1200G_M_5500`.  Its airglow lines are outside most
of the `OFFSET_WINDOWS`, and `measure_fwhm` fails where 6490-6950 Ang is not
covered.  Only `830G_M_8500` has its detectors apart (DET03 and DET07); the
others are mosaics, in which a slit is already one spectrum.
Use Opus 5.6.  Log your work in Logs.

7. Summarize.  Write a table of every sky model (spectrograph, setup,
wavelength range, resolution, number of exposures and nights, whether the
signal was found and masked, the wavelengths filled in from another
source, file name) and save it with the models.  Make one figure per
spectrograph showing all of its models over 6650-6800 Ang with the
convolved Paranal spectrum, with the poorly constrained pixels marked.
List the lines in the models that are absent from Paranal (candidates for
Mauna Kea light pollution, e.g., Ne, Na and Hg lamps) and the limitations
of each model.  Also tabulate the exposures of all spectrographs that show
the Maui Wowie signal, with UT date and time.  Add a short README
describing the files.
Draft a message to the PypeIt team (do not send it): the sky spectrum
`sky_LRISr_600_7500_5460_7950.fits` in PypeIt contains the signal at 6702 and
6721 Ang, and our `long_600_7500_d560` model is the suggested replacement.
Say that it is from one exposure, covers 5548-7498 Ang where the present file
covers 5403-7954 Ang, and has lines filled in at 6689-6713 Ang; attach a figure
of the two.  First check that PypeIt's flexure correction works with the model.
In `signal_regions.ecsv` of LRIS, only `kind` = `signal` is the signal;
`unknown` is the feature at 6553 Ang in the Mark4 exposures.
Use Opus 5.6.  Log your work in Logs.

### Figures

#### PypeIt-Dev HIRES

1. See my answer to question #4 in the Q&A/Reduce section below.
Please create the figure as described in the answer.
If you have an questions or concerns, put them in the `Q&A/Figures` section.
Use Opus.  Log your work in Logs.

## Q&A

### Figures

Questions from Claude (Figures/PypeIt-Dev HIRES prompt #1, 2026-12-27):

1. **Do you accept these lines as the Maui Wowie signal?** They have the
   same 1.33 A spacing as May 09 and fill the slit in the same way, but
   they sit near 6703 A in 2014-2017 and at 6714-6743 A in 1997. The last
   page of the figure shows May 09 for comparison.
>A. Yes, we believe most if not all of those are the Maui Wowie signal.
2. **How should the HIRES sky model cover the affected range?** Only one
   night (2005-07-02, `HS1700+6416`) is free of the lines, because
   `J1218+2951` turns out to have them too. Its continuum is 3 to 20 times
   (or more) higher than in the other exposures, for a reason I have not
   found, so it hides the faint airglow (e.g., 6706.0 and 6706.6 A). I
   suggest: outside the lines, combine all exposures with the lines
   masked; where nearly every exposure is masked, use `HS1700` and mark
   those wavelengths as poorly constrained, with Paranal showing where
   airglow is expected. Do you agree?
>A. Yes, this is a good approach.  Adopt it
3. **Should I search the rest of 5000-7500 A for the comb before building
   the model?** The figure covers 6690-6745 A in order 53 only. I
   recommend it.
>A. Sure, do so.

### Sky models

Question from Claude (Sky models prompt #1, 2026-12-28):

1. **Is the extraction good enough to apply to all HIRES exposures, and
   should the 6726.5 A line of `HS1700+6416` be masked as signal?** See
   `sky_extract_order53.pdf` and Logs/Sky models. I recommend masking it: it
   varies between exposures and fills the slit, like the signal. The other
   exposures can cover that wavelength.
>A. Yes, the extraction looks good.  Yes, mask the 6726.5 A line of `HS1700+6416` as signal,
although I doubt it is the Maui Wowie signal.

Question from Claude (Sky models prompt #2, 2026-12-30):

2. **Should the background between the orders be subtracted?** Prompt #2 did
   not ask for it, but without it adjacent orders disagree by up to a factor
   of 5 or more. I subtract it, and keep it in the `BKG` column so that it can
   be added back. It changes the continuum only, not the lines. It explains
   the bright continuum of `HS1700`: 97% of that is background. I recommend
   keeping the subtraction. See Logs/Sky models, prompt #2.
>A. Yes, keep the subtraction.

Question from Claude (Sky models prompts #3 and #4, 2026-12-30):

3. **Should the 1.3 A of the combined HIRES model that are filled in from
   `HS1700+6416` come from Paranal instead?** `HS1700` has bumps of 3 to 4 sigma
   at 6702.9 and 6703.7 A. All six ESI exposures have nothing there (mean
   0.001 +/- 0.002, against 0.018 e-/s/A/arcsec2 in the HIRES model), and
   neither has Paranal. They are noise or a trace of the signal. I recommend
   the Paranal atlas, scaled to the airglow lines of the model, for these bins
   and for the filled bins of the setups. I have kept `HS1700`, as you asked;
   the bins are flagged. The ESI models are nearly unaffected.
>A. Yes, let's use Paranal for the filled bins.

Questions from Claude (Sky models prompt #5, 2027-01-01):

4. **Should I also mask the feature at 6553 A in the Mark4 models?** In
   `mark4_long_400_8500_d560` (2021-10-11) it fills the slit evenly and rises from
   0.4 to 0.6 to 1.7 times the continuum over three exposures in 24 minutes, so it is not airglow. It is
   also in the Mark4 exposure of 2023-04-17, and in no other LRIS exposure. I do not
   know what it is. I recommend masking it and filling it from HIRES. It is still in
   both models.
>A.  Yes, mask and fill from HIRES

5. **Is the sky spectrum that PypeIt ships for LRIS red to be replaced?**
   `sky_LRISr_600_7500_5460_7950.fits` contains the signal (6702 and 6721 A,
   equivalent width 20 A). PypeIt uses such files to measure flexure. I recommend
   telling the PypeIt team once prompt #7 is done, with our `long_600_7500_d560`
   model as the candidate. It is from one exposure and starts at 5548 A. I have not
   changed PypeIt.
>A.  Yes, we should tell the team and suggest the new model

### Prep

Comments and questions from Claude (prompt #1, 2026-12-26):

**How I understand the goal.** For each spectrograph, a library of
night-sky emission spectra from Mauna Kea, in the observatory frame and
in vacuum wavelengths, uncalibrated (e-/s/pixel), taken from exposures
that do not contain the Maui Wowie signal. A later search then compares
a candidate feature against this library: if the library has a line at
that wavelength and of that relative strength, it is ordinary sky.

**How I propose to get there.**

- *Source of the sky spectrum.* Reduce with PypeIt and take the global
  sky model stored in each `spec2d` file (`SKYMODEL`), sampled along
  each slit/order away from the object. This is better than the
  `BOX_COUNTS_SKY` used in `plots/sky_order.py`, which is the sky inside
  the object aperture only. One spectrum per exposure and per
  slit/order, with wavelength, sky counts, exposure time and the header
  metadata needed later (UT date and time, airmass, pointing, moon).
- *Reductions.* Run the dev-suite reductions with `pypeit_test` in the
  `pypeit14` environment, restricted with `-i` and `-s` to the setups
  we choose. Sky extraction and file writing go in
  `maui_wowie/sky_model/`.
- *Order of work.* HIRES first, because that is where the signal is
  known and where single lines are resolved. Then ESI, LRIS red and
  DEIMOS.
- *Products.* One FITS file per exposure (all orders/slits), plus one
  combined template per setup. I suggest the same layout as the PypeIt
  archive files (`FLUX` and `WAVELENGTH` extensions) for the combined
  templates, so that PypeIt tools can read them.

**What the dev suite offers** (science exposures of 250 s or more):

| Spectrograph | Setups | Long exposures | Nights | Notes |
|---|---|---|---|---|
| `keck_hires` | 13 | 52 | 8 (2005-2017) | All mosaic-era; none from the original detector. 12 red cross-disperser setups, 1 UV |
| `keck_esi` | 7 with long exposures | 42 | 6 (2021-2022) | Echellette mode covers the full optical range in every exposure |
| `keck_lris_red` | 11 | 28 | 11 (2010-2019) | 13 of the 28 are one mask (`multi_400_8500_d560`) |
| `keck_lris_red_orig` | 6 | 7 | 6 (2001-2009) | |
| `keck_lris_red_mark4` | 4 | 10 | 4 (2021-2023) | |
| `keck_deimos` | 21 | about 80 | about 20 (2010-2019) | 28 GB of raw data |

I have not checked which HIRES setups cover 6700-6750 A; that needs the
reductions (or the arcs).

**Two things I noticed.**

- *The Paranal archive spectrum has weak peaks close to the Maui Wowie
  wavelengths.* In `paranal_sky.fits` there are local peaks at 6715.70,
  6716.60, 6718.60, 6719.50 and 6733.85 A, at 1.3 to 1.9 times the local
  continuum. The May 09 features were at 6715.3, 6716.6, 6719.4 and
  6733.4-6733.8 A (vacuum). I do not know whether the Paranal file is in
  air or vacuum; if it is in air, the match is a coincidence of numbers
  (the shift is about 1.85 A here). Even if they do match, the May 09
  lines were about 30 times the continuum in one exposure and absent in
  the other three, which a steady sky line does not do. This needs to be
  settled early, because it decides what "without the signal" means.
- *The archived LRIS spectra will not help much.* Only
  `sky_LRISr_600_7500_5460_7950.fits` (5403-7954 A, 1.25 A pixels)
  covers the signal wavelengths. The two LRIS blue files and the Kast
  file end below 5811 A.

**Questions.**

1. **How do we certify an exposure as signal-free?** This is the main
   design question. Options: (a) you give me the properties of the
   signal (all known wavelengths, when and where it appears) and I
   reject exposures by rule; (b) build the template as a median over
   many exposures from different nights, so that a transient signal is
   rejected statistically; (c) use the Paranal spectrum as the
   signal-free reference, since it is a different site. I would combine
   (b) and (c). Which do you prefer?
>A. Yes, combine (b) and (c).
2. **What is the full wavelength extent of the signal?** I only know of
   6715-6720 A and about 6733.5 A in HIRES order 53. If it is confined
   to the red, I would skip LRIS blue entirely and restrict HIRES to the
   setups that cover it. Is that right?
>A. We will restrict ourselves to 5000-7500 Ang.  You should skip LRIS blue altogether
3. **Is the dev suite a large enough sample?** For HIRES it is 8 nights,
   none before 2005 and none with the original detector that took the
   1997 data. Sky lines vary with time of night, season and solar cycle.
   Should the model be dev suite only for now, or should I also pull
   more nights from KOA (and add the three May 09 exposures that do not
   show the signal)?
>A. I think the 8 nights will be enough.  Be sure to record the wavelength
of the sky spectrum.  Small differences between the old and new HIRES detector
should not matter at the level of our analysis. 
4. **Which DEIMOS setups?** Reducing all 21 setups is many hours and
   tens of GB of output. I suggest starting with four or five that cover
   6700 A at the highest resolution (the 1200G and 830G long-slit and
   mask setups). OK, or do you want all of them?
>A. Use 1200G and 830G and at least one 600ZD setup.
5. **Where do reductions and products go?** `pypeit_test` writes to
   `PypeIt-development-suite/REDUX_OUT` by default. The Data section of
   this prompt names `.../MauiWowie/HIRES`, which reads as copied from
   the HIRES prompt. I suggest reductions in
   `/Users/xavier/Astronomy/data/MauiWowie/sky_model/REDUX_OUT` (via
   `pypeit_test -o`) and sky spectra in
   `/Users/xavier/Astronomy/data/MauiWowie/sky_model/<spectrograph>/`.
   OK?
>A. Have the `pypeit_test` outputs go into their usual `REDUX_OUT` folder.
You will then grab the sky spectra from there.
6. **One spectrum per exposure, a combined template, or both?** I
   suggest both (see Products above). For the echelles, do you want the
   orders kept separate or stitched into one spectrum?
>A. Stitch the orders into one spectrum.  You may wish to ignore the data
at the edges of the orders.
7. **Low-resolution instruments.** At LRIS and DEIMOS resolution the
   6715-6720 A group will be one blended feature sitting among OH lines.
   Is the aim there a template to subtract or compare against at the
   native resolution of each setup, or do you also want the HIRES sky
   convolved down to predict what ordinary sky looks like in each
   instrument?
>A. We want a sky spectrum at the native resolution of each setup.  
And will record one for each.  This is why we want the various DEIMOS setups.
8. **Unknown files in the data folder.** `.../MauiWowie/HIRES` now holds
   about 88,900 files named `ij01.*` to `ij97.*` and `iq02.*` to
   `iq74.*` (about 148 kB each, not FITS), plus `KBCVEL/logs`, added
   between Nov 20 and Dec 13. I did not open them. Are they part of this
   project (they look like reduced HIRES spectra with log sheets), and
   should the sky model use them?
>A. They are part of this project.  They are HIRES spectra provided by Paul 
Butler.  We will come to them after we have a sky model for each spectrograph.

Comments and questions from Claude (prompt #2, 2026-12-26):

**Two checks I made after reading your answers.**

- *The Paranal spectrum is in vacuum.* Five bright airglow lines
  ([O I] 5577, 6300, 6364, Na D2 and one OH line) sit within 0.015 A of
  their vacuum wavelengths. So it is directly comparable with PypeIt
  wavelengths and can serve as the off-site reference (option c).
- *The Paranal coincidence I raised is not meaningful.* Paranal has
  about 60 weak peaks between 6700 and 6755 A, roughly one per 0.9 A,
  so any feature has a Paranal peak within a few tenths of an Angstrom
  by chance. Of the 11 peaks in the last May 09 exposure, only one
  (6716.57 A) is within 0.1 A of a Paranal peak.

**Something new about the signal that affects the design.** In the
May 09 order-53 sky, the peaks in each exposure are evenly spaced by
about 1.33 A, and the pattern sits at a different wavelength in each
exposure:

| Exposure | Peaks above 6 sigma (A, vacuum, observatory frame) |
|---|---|
| 40564 | 6733.81, 6736.47, 6739.11, 6740.43, 6741.79, 6743.15 |
| 43849 | 6734.22, 6736.92, 6740.02 |
| 46585 | 6733.49 (8x continuum), 6736.10, 6737.15, 6738.47, 6739.84 |
| 49499 | 6713.93, 6715.30, 6716.57 (37x), 6717.90, 6719.26, 6720.58 |

Ordinary sky lines do not move from exposure to exposure. If this comb
is the Maui Wowie signal, then (1) it is present at some level in all
four exposures, not only the last, and (2) a median over exposures and
nights (option b) will reject it well, because it rarely lands at the
same wavelength twice. Caveats: this is from the in-aperture boxcar
sky, the weaker peaks are only 1.5-3 times the continuum, and I have
not looked at the 2D frames.

**How I will apply your answers.**

- *Extraction (all instruments).* From each `spec2d` in `REDUX_OUT`,
  take the pixels of each slit/order that are unmasked and away from
  detected objects, and bin them in wavelength using the wavelength
  image. I will save both PypeIt's sky model and the binned data
  themselves (science image minus object model), since the model is a
  smooth fit and could soften or absorb a narrow feature.
- *Wavelengths.* Vacuum, observatory frame (no heliocentric
  correction), saved explicitly with every spectrum, along with the
  measured resolution of the setup (from the arc-line widths).
- *Range.* 5000-7500 A only. This drops LRIS blue, the HIRES UV setup,
  and the far-red LRIS setups (1200/9000 and probably 600/10000); I
  will confirm coverage from the reductions and not from the headers.
- *Combining.* Per setup: scale by exposure time only, then take the
  median over exposures, and save the 16th-84th percentile range with
  it. Per-exposure spectra are kept as well.
- *Paranal.* Convolved to each setup's resolution and saved alongside
  as the reference. One caveat for later: Paranal will lack Mauna Kea
  light pollution (Na and Hg street-lamp lines fall inside 5000-7500 A),
  so "absent in Paranal" does not by itself mean "Maui Wowie".
- *DEIMOS.* The setups in the `pypeit_test` list that match your answer
  are `1200G_M_7750`, `1200G_M_5500`, `830G_L_8100`, `830G_LVM_8400`,
  `830G_M_8100_26`, `830G_M_8500`, `830G_M_9000_dither`, `600ZD_M_6500`
  and `600ZD_tilted`. I will run all nine.

**Corrections to my first survey.**

- The dev suite does have original-detector HIRES data:
  `keck_hires_orig`, three setups of q0913p0715 (`red97`, `red`, `uv`).
- `pypeit_test` only supports two of the ESI folders (`Ech_1x1` and
  `Ech_2x1`): 13 long exposures on two consecutive nights (2022-10-24
  and 25), several of them standard stars. The other ESI folders have
  no PypeIt file in the dev suite.

**Questions.**

9. **Is the 1.33 A comb known to you?** That is, is the Maui Wowie
   signal a set of evenly spaced lines that shifts in wavelength with
   time? If so I will use it as the working description of what the sky
   model must *not* contain.
>A.  That is a crude description of the signal.  It is ok to use it for now
10. **Stitching and the blaze.** Without flux calibration, each echelle
    order carries its own blaze shape, so a stitched spectrum has a
    sawtooth continuum and steps at the joins. I suggest dividing each
    order by the blaze from the flat-field model, converting to counts
    per second per Angstrom, trimming the outer 10% of each order, and
    averaging in the overlaps. Wavelengths with no coverage between
    orders are masked. OK, or do you prefer raw counts with the steps
    left in?
>A. Yes, this is fine
11. **ESI sample.** Two consecutive nights is thin for the median
    approach. Should I also reduce the other four ESI echellette folders
    (`1arc_1x1`, `50arc_1x1`, `75arc_1x1`, `75arc_1x2`; four more nights
    in 2021) by running `pypeit_setup` on them myself, or stay with what
    `pypeit_test` supports?
>A. Yes, let us try to reduce all of the `1x1` data
12. **`keck_hires_orig` dev-suite data.** Include the two red setups of
    q0913p0715 in the HIRES model? They are the same detector as the
    1997 data.
>A. Yes, include them.
13. **Go-ahead for the reductions.** The next step I propose is HIRES
    only: `pypeit_test reduce -i keck_hires` in `pypeit14` (output to
    the usual `REDUX_OUT`), then the extraction code and one stitched
    sky spectrum plotted against Paranal for you to judge, before the
    other instruments. OK?
>A. That might be the case, but we are going to write a set of prompts 
and then execute them.  Do not proceed with any reductions yet.

Comments from Claude (prompt #3, 2026-12-26):

**A correction to my survey.** The "long exposure" counts in my
prompt #1 table selected frames by exposure time alone, so they include
long flats and other calibrations. For ESI the error is large: I
checked the frame types and the real numbers are

| ESI folder | Night | Object frames of 250 s or more | In `pypeit_test` |
|---|---|---|---|
| `1arc_1x1` | 2021-04-04 | 3 | no |
| `50arc_1x1` | 2021-06-05 | 3 | no |
| `75arc_1x1` | 2021-05-03 | 3 | no |
| `Ech_1x1` | 2022-10-24 | 2 | yes |
| `75arc_1x2` | 2021-06-05 | 1 | no |
| `Ech_2x1` | 2022-10-25 | 0 | yes |

So "all of the `1x1` data" is 11 long object frames on four nights,
some of which may be standard stars, and each slit width has only two
or three. A median of three exposures rejects a transient feature only
weakly. I have not rechecked the counts for HIRES, LRIS and DEIMOS;
treat those as upper limits. The first Reduce prompt redoes the
inventory by frame type.

**How I read two of your answers.**

- *ESI, "all of the `1x1` data":* `1arc_1x1`, `50arc_1x1`, `75arc_1x1`
  and `Ech_1x1`. I left out `50arc_clear` (it mixes three nights and a
  multi-hole mask, and appears to share its science frames with
  `Ech_1x1`), and the two binned folders.
- *Sky-spectrum location:* you answered where the reductions go but not
  where the sky spectra go. The prompts use
  `/Users/xavier/Astronomy/data/MauiWowie/sky_model/<spectrograph>/`.

**The prompts.** I have written them under Prompts/Reduce (5 prompts)
and Prompts/Sky models (7 prompts). They follow our decisions; three
choices in them are mine and easy to change:

- The first Sky models prompt stops after one HIRES setup and a figure
  against Paranal, so you can judge the extraction before it is applied
  everywhere.
- Each model is tested against the four May 09 Q1645+5520 exposures
  (Sky models #3), using the 1.33 Ang comb as the working description
  of the signal.
- Threads: 4 for HIRES, ESI and LRIS, 2 for DEIMOS (the machine has 18
  cores and 128 GB; 929 GB of disk is free).

I have no further questions. Edit the prompts as you see fit.

### Reduce

Questions from Claude (Reduce prompt #1, 2026-12-26):

1. **`pypeit_test` reduces only part of the data.** The dev-suite PypeIt
   files comment out or omit many of the exposures. Of the long
   (250 s or more) non-standard object frames in supported setups, it
   would reduce 25 of 31 for red HIRES, 22 of 45 for LRIS red (one
   exposure in nearly every setup) and 12 of 26 for the nine DEIMOS
   setups. With one exposure there is no median. I suggest that for
   setups with unused frames I run `run_pypeit` on a copy of the
   dev-suite PypeIt file with those frames added, writing to a separate
   folder so the standard dev-suite output is not disturbed. OK, or
   `pypeit_test` only?
>A.  Yes, it is ok to add those additional frames as you describe
2. **Nearly every setup is a single night.** Only one agreed setup
   (HIRES `J0100+2802_H204Hr_RED_C1_ECH_0.75`) has science frames from
   two nights. A median within one setup therefore rejects a signal that
   moves between exposures, but not one that is steady over a night. For
   HIRES, should I also make a combined model over all setups (8 nights
   for the mosaic detector), after smoothing to a common resolution? I
   recommend this in addition to the per-setup models.
>A. Yes, we will want a combined model over all 8 setups smoothed to a common resolution.
3. **ESI `Ech_1x1` has only standard stars** (BD+28 4211, 200 s; Feige 34
   and G191-B2B, 400 s each), and Reduce prompt #3 says to drop
   standards. If I do, ESI has 8 science frames on 3 nights, from the
   other three folders. Should I keep the `Ech_1x1` standards for their
   sky? I suggest keeping them, flagged, because the sky can still be
   measured away from the star.
>A.  No, ignore the standards for the sky model.  They will be too short of exposures

Question from Claude (Reduce prompt #2, 2026-12-27):

4. **Most of the HIRES sample seems to contain the signal.** In 22 of the
   27 mosaic-detector exposures that cover 6703 A there is a bright,
   narrow, variable line at 6698-6705 A (usually 6703.4-6704.5 A), often
   with fainter lines spaced by about 1.33 A, as on May 09. Paranal has
   nothing bright there. Details are in Logs/Reduce, prompt #2. Because
   the line returns at nearly the same wavelength on different nights, a
   median will **not** remove it; what I wrote in the Prep #2 comments
   (that it rarely lands at the same wavelength twice) is wrong. I
   suggest: (a) measure this range only from exposures where it is not
   seen (the four of `HS1700+6416`, 2005-07-02; perhaps `J1218+2951`),
   with Paranal as a check; (b) mask the lines in the other exposures
   before combining; (c) search every exposure for the comb over
   5000-7500 A first, in case it is elsewhere too. Do you agree, and is
   this the signal you know?
>A. I am surprised it is that common.  Can you make a figure describing what
you have found for these exposures?  It may need to be multiple pages.
Put that script in `maui_wowie/plots/` and reuse any previous code in that folder
that you can.  Call this new plot `pypeit_dev_hires_maui.pdf` and the script
to generate it `pypeit_dev_hires_maui.py`.  Include the date in the figure.

Question from Claude (Reduce prompt #3, 2026-12-30):

5. **How should I use the two contaminated Wolf-Rayet exposures (WR 104 and
   WR 125)?** Most of their "sky" continuum is light of the star. I suggest
   leaving both out of the ESI sky model, so that the 0.5 arcsec model comes
   from the WR 98a exposure alone (1450 s, clean, but with nebular lines and
   the signal). See Logs/Reduce, prompt #3.
>A. Agreed, leave both of those out

Question from Claude (Reduce prompt #4, 2026-12-31):

6. **Should I leave the two 600/10000 long-slit setups out of the LRIS sky
   models?** `long_600_10000_d680` (current and mark4 detectors) starts at
   7327 and 7292 A, so it covers only the last 200 A of 5000-7500 A and not the
   range of the signal. I recommend leaving both out.
>A. Yes, leave those two out. (Answered in the chat, 2027-01-01.)
>A. Yes, leave both out

Question from Claude (Reduce prompt #5, 2027-01-01):

7. **Should I also reduce the red half of `1200G_M_5500`?** The dev-suite file reduces only
   detector 2, which ends at 5400-5700 A. Detector 6 should cover about 5600-6900 A, with
   eight exposures on one night (2018-03-15), i.e., the signal range at high resolution.
   I recommend it, with the mosaic (2,6), in `REDUX_EXTRA`; about an hour. The dev suite
   has not tested this, so it may need other parameters.


## Logs

### Prep

#### 2026-12-26 -- Prompt #1: read context, survey data (no reductions run)

Read: `explore_hires.md` (prompts, Q&A and logs),
`PypeIt/AGENTS.md`, the `sky_spec` README and the headers of the
archived sky spectra, and the primary headers of every raw frame in the
dev-suite folders for `keck_hires`, `keck_esi`, `keck_lris_red`,
`keck_lris_red_orig`, `keck_lris_red_mark4` and `keck_deimos`. No code
was added to the repository and no data were reduced or downloaded.

Archived sky spectra in `pypeit/data/sky_spec`:

| File | Coverage (A) | Pixel (A) | Note |
|---|---|---|---|
| `paranal_sky.fits` | 3000-10000 | 0.05 | Line FWHM about 0.2 A near 6866 A; flux unit dimensionless |
| `sky_LRISr_600_7500_5460_7950.fits` | 5403-7954 | 1.25 | Only LRIS file covering 6700 A |
| `sky_LRISb_400.fits` | 2067-5811 | 1.04 | |
| `sky_LRISb_600.fits` | 3104-5551 | 1.24 | |
| `sky_kastb_600.fits` | 3352-5543 | 1.85 | Lick, not Keck |
| `sky_single_mg.dat` | -- | -- | Vacuum sky-line list for flexure |

Dev-suite data: see the table in Q&A/Prep. Counts are frames with
exposure time of 250 s or more, from the headers; they include a few
long standard-star exposures. Sizes on disk: HIRES 3.2 GB, ESI 1.1 GB,
LRIS red (three detectors) 2.1 GB, DEIMOS 28 GB.

Other findings:

- `./pypeit_test` fails in the default shell (`No module named numpy`);
  it has to be run inside `pypeit14`. I have not run it there yet.
- `PypeIt-development-suite/REDUX_OUT` holds no Keck HIRES, ESI, DEIMOS
  or LRIS red reductions (only `mac_port`, `vlt_fors2` and
  `vlt_fors2_mxu_dev`), so everything has to be reduced.
- Paranal peaks near the Maui Wowie wavelengths, and the unknown files
  in the HIRES data folder: see Q&A/Prep.
- In `1997-05-29_Q1645+5520/` there are `spec1d`/`spec2d` files from the
  May 09 reduction sitting at the top level, outside any
  `keck_hires_orig_A` folder. They look misplaced; I left them alone.

Not done: I did not check the wavelength frame (air or vacuum) of
`paranal_sky.fits`, and I did not determine which HIRES setups cover
6700-6750 A.

#### 2026-12-26 -- Prompt #2: answers read, two checks (no reductions run)

Read your answers to questions 1-8 and replied in Q&A/Prep (design
decisions and questions 9-13). No code was added to the repository and
nothing was reduced; the two checks below were throwaway scripts.

- **Paranal wavelength frame: vacuum.** Flux-weighted centroids in
  `paranal_sky.fits` against vacuum (air) wavelengths: [O I] 5578.897
  vs 5578.887 (5577.338); [O I] 6302.043 vs 6302.046 (6300.304); [O I]
  6365.533 vs 6365.536 (6363.776); Na D2 5891.583 vs 5891.583
  (5889.951); OH 6865.866 vs 6865.851 (6863.955).
- **May 09 order 53 against Paranal.** Peaks found in each exposure's
  boxcar sky (`load_sky` from `plots/sky_order.py`, 6700-6755 A,
  prominence above 6 times the MAD-based scatter) and matched to the
  nearest of 59 Paranal peaks in the same range. Result: no systematic
  match, and an evenly spaced pattern of about 1.33 A that changes
  wavelength between exposures (table in Q&A/Prep). The 1.33 A value is
  from the six peaks of exposure 49499 (spacings 1.37, 1.27, 1.33, 1.36,
  1.32 A); the other exposures show spacings of 1.3-1.4 A or multiples
  of it.
- **`pypeit_test` setup lists** (`test_scripts/setups.py`): `keck_esi`
  has `Ech_1x1` and `Ech_2x1` only; `keck_deimos` has 13 setups, nine of
  them 1200G, 830G or 600ZD; `keck_hires` has 12 (11 red, 1 UV);
  `keck_hires_orig` has 3. `RAW_DATA/keck_hires_orig` exists; I missed
  it in the prompt #1 survey.

Not done: `pypeit_test` has still not been run in `pypeit14`; setup
wavelength coverage is still unconfirmed; the 2D frames of May 09 have
not been inspected for the comb.

#### 2026-12-26 -- Prompt #3: answers read, prompts written (no reductions run)

Read your answers to questions 9-13. Wrote 5 prompts under
Prompts/Reduce and 7 under Prompts/Sky models, and a closing comment in
Q&A/Prep. No code was added to the repository and nothing was reduced.

One check, with a throwaway script: the frame types of every file in
the `keck_esi` dev-suite folders (`OBSTYPE`, `OBSMODE`, `BINNING`,
`SLMSKNAM`). Result in the Q&A/Prep table. It showed that my prompt #1
counts of "long exposures" were inflated by long calibration frames
(ESI: I reported 42; the number of object frames of 250 s or more is 12
across all folders, 11 in the four `1x1` folders). The counts for the
other spectrographs used the same flawed selection and have not been
rechecked.

Machine: 18 cores, 128 GB of memory, 929 GB of free disk.

### Reduce

#### 2026-12-26 -- Prompt #1: inventory of the dev-suite data (nothing reduced)

Code: `maui_wowie/sky_model/inventory.py` (new, with `__init__.py`). Run
with `conda run -n pypeit14 python -m maui_wowie.sky_model.inventory`
(13 s; options `--devsuite`, `--outdir`, `--spectrographs`,
`--min_exptime`, `--nproc`).

Output, in `/Users/xavier/Astronomy/data/MauiWowie/sky_model/`:

- `devsuite_inventory.ecsv`: 226 object frames, one row each. Besides
  the columns you asked for: PypeIt frame type, J2000 pointing,
  disperser, central wavelength, dichroic, `archive_std`,
  `in_pypeit_file` and `duplicate`.
- `devsuite_inventory_summary.ecsv`: one row for each of the 73 setup
  folders, including the UV and other setups we will not use.

Method: frames are typed by PypeIt with the `pypeit_setup` rules; object
frames are those typed `science` or `standard`. A frame counts as a
standard if PypeIt typed it so, or if it points within 10 arcmin of a
star in PypeIt's archive (this catches long standards that PypeIt types
as `science`, e.g. Feige 34). `in_pypeit_file` says whether the
dev-suite PypeIt file reduces the frame. Sub-folders such as `removed`
are not read.

Check: UT date, UT time and exposure time agree with the raw headers for
all 226 frames.

Totals for object frames of 250 s or more, not counting duplicates:

| Spectrograph | Long | Standards | Science | Science nights | Science in supported setups |
|---|---|---|---|---|---|
| `keck_hires` | 52 | 16 | 36 | 9 | 33 |
| `keck_hires_orig` | 5 | 1 | 4 | 3 | 4 |
| `keck_esi` | 12 | 3 | 9 | 3 | 0 |
| `keck_lris_red` | 28 | 0 | 28 | 11 | 28 |
| `keck_lris_red_orig` | 7 | 0 | 7 | 6 | 7 |
| `keck_lris_red_mark4` | 10 | 0 | 10 | 4 | 10 |
| `keck_deimos` | 73 | 0 | 73 | 20 | 30 |

Setups we plan to use. "Science" is long, non-standard, unique frames;
"used" is how many of those the dev-suite PypeIt file reduces:

| Setup | Long | Science | Nights (science) | Used |
|---|---|---|---|---|
| **HIRES** `HS1700+6416_H45aH` | 6 | 4 | 1 | 2 |
| `J0100+2802_H204Hr` ECH -0.82 | 4 | 3 | 1 | 2 |
| `J0100+2802_H204Hr` ECH 0.75 | 4 | 3 | 2 | 3 |
| `J0100+2802_H237Hr` ECH -0.91 | 6 | 4 | 1 | 4 |
| `J0100+2802_H237Hr` ECH 0.88 | 5 | 3 | 1 | 3 |
| `J0100+2802_N255Hr` ECH 0.74 | 5 | 3 | 1 | 2 |
| `J0306+1853_U074` ECH -0.86 | 4 | 2 | 1 | 2 |
| `J0306+1853_U074` ECH 0.72 | 5 | 2 | 1 | 2 |
| `J1218+2951_U116Hr` | 1 | 1 | 1 | 1 |
| `J1723+2243_W241` ECH -0.15 | 4 | 4 | 1 | 2 |
| `J1723+2243_W241` ECH 0.08 | 2 | 2 | 1 | 2 |
| **HIRES orig** `q0913p0715_red97` | 3 | 2 | 1 | 2 |
| `q0913p0715_red` | 1 | 1 | 1 | 1 |
| **ESI** `1arc_1x1` | 3 | 3 | 1 | none (unsupported) |
| `50arc_1x1` | 3 | 3 | 1 | none (unsupported) |
| `75arc_1x1` | 3 | 2 | 1 | none (unsupported) |
| `Ech_1x1` | 2 | 0 | 0 | 0 |
| **LRIS red** `multi_400_8500_d560` | 13 | 13 | 1 | 1 |
| `multi_600_5000_d560` | 4 | 4 | 1 | 1 |
| `multi_1200_9000_d680` | 3 | 3 | 1 | 1 |
| eight other `keck_lris_red` setups | 1 each | 1 each | 1 each | 1 each |
| `keck_lris_red_orig` `long_400_8500_d560` | 2 | 2 | 1 | 1 |
| five other `keck_lris_red_orig` setups | 1 each | 1 each | 1 each | 1 each |
| `mark4` `long_400_8500_d560` | 3 | 3 | 1 | 1 |
| `mark4` `long_600_10000_d680` | 2 | 2 | 1 | 2 |
| `mark4` `multi_1200_9000_d680` | 4 | 4 | 1 | 1 |
| `mark4` `multi_600_10000_slitmask` | 1 | 1 | 1 | 1 |
| **DEIMOS** `1200G_M_7750` | 3 | 3 | 1 | 3 |
| `1200G_M_5500` | 8 | 8 | 1 | 1 |
| `830G_L_8100` | 5 | 5 | 1 | 1 |
| `830G_LVM_8400` | 1 | 1 | 1 | 1 |
| `830G_M_8100_26` | 2 | 2 | 1 | 1 |
| `830G_M_8500` | 1 | 1 | 1 | 1 |
| `830G_M_9000_dither` | 2 | 2 | 1 | 2 |
| `600ZD_M_6500` | 2 | 2 | 1 | 1 |
| `600ZD_tilted` | 2 | 2 | 1 | 1 |

Four LRIS red setups have no long object frame, so there is little or
nothing for a sky model: `keck_lris_red` `long_300_5000_d560`, and
`keck_lris_red_orig` `long_1200_7500_d560`, `long_600_7500_d680` and
`long_900_5500_d560`.

Things to know:

- **Corrections to earlier notes.** The HIRES and LRIS long-frame counts
  in the Prep #1 table were right; DEIMOS is 73, not about 80. The
  Prep #3 ESI table counted standards: `75arc_1x1` has 2 science frames
  (the third is HZ 43) and `Ech_1x1` has none.
- **One supported HIRES setup list differs from the folders:**
  `J0100+2802_N255Hr` ECH -0.84 (3 science frames) is on disk but not in
  `pypeit_test`, so it is not among the 11 red setups.
- **Most DEIMOS PypeIt files reduce only one detector or mosaic pair**
  (`detnum`), e.g. (3,7). `1200G_M_5500` uses detector 2 alone, so only
  one half of its wavelength range. This is enough for a sky spectrum
  but matters for Sky models prompt #6.
- **Bright, extended or unusual targets.** The ESI `50arc_1x1` targets
  are Wolf-Rayet stars (WR 98a, 104, 125), so the sky there needs care.
- **Duplicates** (10 frames, flagged): ESI `50arc_clear` repeats
  `Ech_1x1`; DEIMOS `QL` repeats other setups; `830G_L_8100` holds two
  exposures twice under different names.
- **Untyped frames** (6): three DEIMOS alignment images, one bias and
  two short exposures (20 s and 120 s) with inconsistent headers. None
  is a long object frame.
- The central wavelength is missing (0 in the header) for part of
  `mark4` `long_400_8500_d560`; it is masked in the table.

Not done: wavelength coverage is not established here; the central
wavelengths are only the header values.

#### 2026-12-27 -- Prompt #2: HIRES reductions

Followed your answers to Q&A/Reduce 1-3. (The combined 8-night HIRES
model belongs to Sky models #3; that prompt does not mention it yet.
Ignoring standards leaves `Ech_1x1` with nothing to use in Reduce #3.)

Code: `maui_wowie/sky_model/run_devsuite.py` (new), run as

    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_hires
    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_hires_orig
    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_hires --extra

(`-s` setups, `-t` threads, `--report_only`). The first two call
`pypeit_test reduce`. `--extra` runs `run_pypeit` on a copy of the
dev-suite PypeIt file with the unused science frames added, and rejects
frames whose configuration differs from that of the setup.
`inventory.py`: the standard-star selection is now a function
(`standard_frames`) shared by both scripts; its output is unchanged.

PypeIt 3.0.2.dev49+g702cb79c1, on your current branch `ql_shane_kast`.
PypeIt and the dev suite were not modified.

Output:

- `PypeIt-development-suite/REDUX_OUT/keck_hires` (24 GB) and
  `REDUX_OUT/keck_hires_orig` (0.9 GB).
- `/Users/xavier/Astronomy/data/MauiWowie/sky_model/REDUX_EXTRA/keck_hires`
  (7.1 GB): the three setups with added frames. These hold **all** science
  frames of the setup, so use them instead of the `REDUX_OUT` versions;
  using both would count exposures twice.
- `reduction_*.ecsv` and `pypeit_test_*` in
  `/Users/xavier/Astronomy/data/MauiWowie/sky_model/`.

**All 16 runs completed**, in 2 hours of wall time. Every science frame has
a `spec2d` and a `spec1d` file, and no order is duplicated:

| Setup | Science frames | Time (min) | Orders | Wavelengths (A) | Orders in 5000-7500 A |
|---|---|---|---|---|---|
| `HS1700+6416_H45aH` | 2 | 40 | 44-97 | 3645-8177 | 24 |
| `J0100+2802_H204Hr` ECH -0.82 | 2 | 23 | 35-62 | 5671-10229 | 16 |
| `J0100+2802_H204Hr` ECH 0.75 | 3 | 25 | 35-62 | 5729-10321 | 15 |
| `J0100+2802_H237Hr` ECH -0.91 | 4 | 34 | 36-65 | 5418-9940 | 19 |
| `J0100+2802_H237Hr` ECH 0.88 | 3 | 32 | 36-66 | 5407-10043 | 19 |
| `J0100+2802_N255Hr` ECH 0.74 | 2 | 19 | 36-67 | 5302-9985 | 20 |
| `J0306+1853_U074` ECH -0.86 | 2 | 22 | 36-68 | 5195-9903 | 22 |
| `J0306+1853_U074` ECH 0.72 | 2 | 21 | 36-66 | 5381-10026 | 19 |
| `J1218+2951_U116Hr` | 1 | 25 | 43-93, no 67 | 3799-8356 | 23 |
| `J1723+2243_W241` ECH -0.15 | 2 | 13 | 39-75 | 4709-9216 | 24 |
| `J1723+2243_W241` ECH 0.08 | 2 | 12 | 39-75 | 4716-9229 | 24 |
| `q0913p0715_red97` (orig) | 2 | 7 | 59-98 | 3619-6074 | 13 |
| `q0913p0715_red` (orig) | 1 | 6 | 61-103 | 3444-5885 | 11 |
| extra: `HS1700+6416_H45aH` | 4 | 52 | 44-97 | 3645-8177 | 24 |
| extra: `J0100+2802_N255Hr` ECH 0.74 | 3 | 24 | 36-67 | 5302-9985 | 20 |
| extra: `J1723+2243_W241` ECH -0.15 | 4 | 19 | 39-75 | 4709-9216 | 24 |

- **Every setup covers part of 5000-7500 A.** Only `HS1700`, `J1218` and
  the two `J1723` setups cover all of it; the rest start at 5195-5729 A,
  and the two original-detector setups stop at 6074 and 5885 A, short of
  the signal region. The limits are those of the outermost orders; I have
  not mapped gaps between orders.
- Unique science frames available: 30 (mosaic, 8 nights) and 3 (original,
  2 nights).
- **One frame was not added:** HI.20151214.29200 (BR0353-3820) is in the
  `J0100+2802_H204Hr` ECH -0.82 folder but was taken with another filter
  and other angles (kv418, ECHANGL -0.73, XDANGL 0.92).
- Wavelength solutions are good: median RMS 0.10-0.19 pixels per setup
  for orders in 5000-7500 A, worst order 0.31.

Orders with a sky problem:

- `J1218+2951` order 67 (near 5300 A) was rejected (`BADSKYSUB`).
- The local sky fit failed, and PypeIt fell back to the global sky, in
  `J0100_H204Hr` ECH -0.82 order 50; `J0100_N255Hr` orders 36 and 43;
  `J1723` ECH 0.08 order 58; and `J0306` ECH -0.86 **order 53** in all
  three exposures. In the last case a gap between detectors crosses the
  order, masking 40% of its pixels at 6705-6750 A. The data there are
  usable, but the PypeIt sky model is visibly too high; use the data
  spectrum.

**The signal appears to be in most of these data.** While checking order
53 I found bright narrow lines that are not in Paranal, and then searched
all 30 mosaic exposures (median over the slit of the science image minus
the object model, observatory frame, 6690-6715 A; the airglow lines at
6706.0 and 6706.6 A excluded). Peak counts and ratio to the continuum:

| Night | Setup | Peak wavelength (A), ratio to continuum |
|---|---|---|
| 2005-07-02 | `HS1700` | none, in 4 exposures |
| 2014-10-15 | `J0100_N255Hr` | 6704.1 (10x), 6704.1 (9x), 6704.0 (7x) |
| 2015-11-02 | `J0100_H237Hr` ECH -0.91 | 6698.7 (5x), 6703.5 (182x), 6701.9 (9x), 6703.1 (7x) |
| 2015-11-02 | `J0100_H237Hr` ECH 0.88 | not covered below 6707.7, in 3 exposures |
| 2015-12-14 | `J0100_H204Hr` ECH -0.82 | 6701.7 (18x), 6703.6 (306x) |
| 2015-12-14, 15 | `J0100_H204Hr` ECH 0.75 | 6704.0 (3x), 6704.1 (5x), 6703.9 (4x) |
| 2016-03-30 | `J1218` | 6696.5 (4x; 7 counts, not significant) |
| 2017-06-14 | `J1723` ECH 0.08 | 6703.9 (10x), 6703.4 (134x) |
| 2017-06-14 | `J1723` ECH -0.15 | 6703.5 (53x), 6703.5 (7x), 6703.4 (6x), 6703.5 (26x) |
| 2017-10-27 | `J0306` ECH -0.86 | 6704.2 (85x), 6704.1 (21x) |
| 2017-10-27 | `J0306` ECH 0.72 | 6704.3 (7x), 6704.5 (4x) |

- So it is in 22 of the 27 exposures that cover 6703 A, on 6 of the 8
  mosaic nights (not 2005-07-02, nor clearly 2016-03-30).
- Several exposures show the comb. Best case, HI.20151102.33523: 6697.85,
  6699.15, 6700.55, 6701.85, 6703.25, 6704.55 A, a mean spacing of
  1.34 A.
- It fills the slit and changes in strength by more than 10 times between
  consecutive exposures on the same night, so it is not airglow.
- My interpretation, not established: evenly spaced lines with one
  dominant line, whose position shifts, are what a multimode laser diode
  near 670 nm looks like. That would be a light source in the dome or
  instrument, or a laser scattered into the beam.
- This was a throwaway script on a narrow range. I have not searched the
  rest of 5000-7500 A. See Q&A/Reduce question 4.

#### 2026-12-30 -- Prompt #3: ESI reductions

There were no new answers in Q&A/Reduce since prompt #2; your answer 3
(ignore the standards) is followed.

Code: `maui_wowie/sky_model/run_esi.py` (new), run as

    conda run -n pypeit14 python -m maui_wowie.sky_model.run_esi

(`-s` setups, `-t` threads, `--setup_only`, `--report_only`). It runs
`pypeit_setup`, edits the PypeIt file and runs `run_pypeit`. PypeIt and the dev
suite were not modified. PypeIt 3.0.2.dev49+g702cb79c1.

Output: `REDUX_OUT/keck_esi/<setup>` (5.8 GB), and `reduction_keck_esi.ecsv` and
`reduction_keck_esi_orders.ecsv` (one row per order and object) in
`/Users/xavier/Astronomy/data/MauiWowie/sky_model/`.

**All three setups completed**, in 26 minutes in parallel. All 8 science frames
have a `spec2d` and a `spec1d` file:

| Setup | Science frames | Time (min) | Orders | Wavelengths (A) | Orders in 5000-7500 A |
|---|---|---|---|---|---|
| `1arc_1x1` | 3 | 22 | 6-15 | 3794-10931 | 5 |
| `50arc_1x1` | 3 | 26 | 6-15, no 14 | 3758-10934 | 5 |
| `75arc_1x1` | 2 | 18 | 6-15 | 3788-10935 | 5 |

Orders 12 to 8 cover 5000-7500 A without gaps: 4680-5477, 5104-5973, 5612-6568,
6233-7295 and 7009-8204 A.

**Changes to the PypeIt files made by `pypeit_setup`:**

- The four standards were removed (HZ 43, Feige 34, BD+25 3941, WR 137).
- The flats are also typed `scattlight`, and the bias frames are not used, as in
  the dev-suite file of `Ech_1x1`. Without the first, PypeIt does not subtract
  scattered light, because `pypeit_setup` does not assign that type for ESI.
- `75arc_1x1`: PypeIt crashed at first (IndexError in `map_fwhm`). The lamps were
  taken separately, and the clipping in the average of the arcs removed the CuAr
  lines, which are in one frame of three. The clipping is now off for the arcs.
- `50arc_1x1`: the arcs are only 10 s long, and PypeIt rejected orders 11-15. The
  threshold of the cross-correlation is now 0.25 (default 0.5). Each exposure
  uses the arc of its own target, because the first arc is offset by 0.45 pixels
  from the other two.

**Wavelengths.** Airglow lines (5578.9, 6302.0 and 6365.5 A) are within 0.15 A
of their known wavelengths (0.23 A in one case, in WR 125); Na I and the OH lines above 7200 A, partly blended,
within 0.3 A. A pixel is 0.21-0.29 A. The arcs of `1arc_1x1` and `75arc_1x1` were
taken in the afternoon, so flexure is expected.

- In `50arc_1x1`, order 12 (used for 5000-5104 A only) has just 4 or 5 arc lines.
  Its wavelengths come from the fit to all orders and agree with those of the
  other setups to 0.2 A for WR 98a and WR 104, but are off by up to 0.8 A for
  WR 125.
- Failures that do not matter here: order 14 of `50arc_1x1` was rejected, and the
  local sky fit failed in order 15 of six exposures (below 4400 A).

**Is the sky contaminated by the Wolf-Rayet stars?** Yes for two of three. Median
sky (e-/hour/pixel) in order 9, 6233-7295 A, after removing the object:

| Target | Star / sky | Sky at the slit ends | PypeIt sky model |
|---|---|---|---|
| WR 98a | 39 | 36 | 38 |
| WR 104 | 600 | 139 | 198 |
| WR 125 | 560 | 141 | 163 |

- **WR 98a is usable.** The sky is flat along the slit. Only order 8 (above
  7009 A) shows traces of the star in the sky.
- **WR 104 and WR 125 are contaminated.** The sky rises towards the star, and is
  four times higher than for WR 98a even at the ends of the slit, 0.6 to 1.9
  hours later the same night. About three quarters of it is therefore probably
  light of the star. In WR 104 the broad emission of the star near 6580 A is
  visible in it.
- All three have nebular lines that are not sky. H alpha is strong in WR 104 and
  WR 125; [N II] 6585.3 A and **[S II] 6718.3 and 6732.7 A, inside the range of the
  signal,** are clear in WR 98a and WR 104.

**The signal seems to be in the ESI data too.** A line that fills the slit, is not
in Paranal, and differs in wavelength between nights:

| UT date | Exposure | Strongest line (A) | Equivalent width (A) |
|---|---|---|---|
| 2021-04-04 | ES.20210404.24564 | 6717.3 | 18.5 |
| 2021-04-04 | ES.20210404.25219 | 6716.1 | 11.5 |
| 2021-04-04 | ES.20210404.25875 | 6716.1 | 15.0 |
| 2021-05-03 | ES.20210503.40417 | 6723.1 | 1.0 |
| 2021-05-03 | ES.20210503.46524 | 6723.1 | 1.8 |
| 2021-06-05 | ES.20210605.42843 (WR 98a) | 6723.1 | 5.6 |

- In WR 98a, fainter lines follow at 6724.3, 6725.8, 6727.0 and 6728.8 A, a mean
  spacing of 1.4 A, like the comb. The 0.5 arcsec slit (0.8 A) partly resolves
  it, contrary to what I assumed in Sky models prompt #4.
- The two contaminated exposures are too noisy to tell.
- So every ESI night (3 of 3) has it, and no clean exposure is free of it. The
  equivalent widths are from a quick sum over 6690-6745 A without [S II], and
  include weak airglow (up to about 1 A), so those of 2021-05-03 are uncertain.
- Throwaway check, plotted in `keck_esi/esi_line_check.png` in the folder above.

I added these facts to Sky models prompt #4, and a question in Q&A/Reduce.

#### 2026-12-31 -- Prompt #4: LRIS red reductions

There were no new answers in Q&A/Reduce since prompt #3.

Code: `maui_wowie/sky_model/run_devsuite.py`, extended for LRIS. Run as

    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_lris_red -t 5
    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_lris_red_orig \
        -t 2 -s long_150_7500_d500 long_300_5000 long_400_8500_d560 long_600_10000_d460 \
        long_831_8200_d460 multi_600_5000_d500 long_1200_7500_d560
    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_lris_red_mark4 \
        -t 2 -s long_400_8500_d560 long_600_10000_d680 multi_600_10000_slitmask

and with `--extra` for the setups below. PypeIt and the dev suite were not modified.

Output:

- `REDUX_OUT/keck_lris_red` (7.4 GB), `keck_lris_red_orig` (2.6 GB) and
  `keck_lris_red_mark4` (3.6 GB).
- `REDUX_EXTRA/keck_lris_red*` (8.0 GB), in
  `/Users/xavier/Astronomy/data/MauiWowie/sky_model/`. These hold all science frames
  of the setup, so use them instead of the `REDUX_OUT` versions.
- `reduction_keck_lris_red*.ecsv`, and **`reduction_keck_lris_red*_slits.ecsv` with the
  wavelength range of every slit**, in the same folder.

**All 20 setups and all 4 `--extra` runs completed**, in 33 minutes, with up to 13
setups at a time. Every science frame is in a `spec2d` file. "det" is given where
only one of the two detectors was reduced; slits are per exposure, without alignment boxes;
"signal" is the number of slits that cover 6690-6745 A:

| Setup | Frames | Time (min) | Slits | Blue end (A) | Red end (A) | Signal |
|---|---|---|---|---|---|---|
| **LRIS red** `long_150_7500_d560` (det 2) | 1 | 2 | 1 | 1266 | 13984 | 1 |
| `long_400_8500_longread` (det 2) | 1 | 2 | 1 | 5429 | 10286 | 1 |
| `long_600_7500_d560` | 1 | 6 | 2 | 5548 | 8824 | 2 |
| `long_600_10000_d680` | 1 | 5 | 2 | 7327 | 10627 | 0 |
| `long_1200_7500_d560` (det 1) | 1 | 1 | 1 | 5481 | 7135 | 1 |
| `mulit_831_8200_d560` (det 2) | 1 | 11 | 19 | 6462-7252 | 8843-9641 | 5 |
| `multi_400_8500_d560` | 1 | 7 | 28 | 2296-5411 | 8125-10214 | 28 |
| `multi_600_5000_d560` | 1 | 9 | 22 | 4717-6074 | 7978-9331 | 22 |
| `multi_900_5500_d560` (det 1) | 1 | 5 | 3 | 5237-5441 | 7442-7760 | 3 |
| `multi_1200_9000_d680` (det 2) | 1 | 6 | 7 | 7667-7896 | 9283-9514 | 0 |
| **Original** `long_150_7500_d500` | 1 | 5 | 1 | 2094 | 14071 | 1 |
| `long_300_5000` | 1 | 2 | 1 | 5009 | 9844 | 1 |
| `long_400_8500_d560` | 1 | 2 | 1 | 5572 | 9382 | 1 |
| `long_600_10000_d460` | 1 | 3 | 1 | 7573 | 10167 | 0 |
| `long_831_8200_d460` | 1 | 1 | 1 | 5074 | 6945 | 1 |
| `long_1200_7500_d560` (100 s) | 1 | 3 | 1 | 6328 | 7627 | 1 |
| `multi_600_5000_d500` | 1 | 5 | 14 | 3874-4943 | 6430-7483 | 11 |
| **Mark4** `long_400_8500_d560` | 1 | 9 | 1 | 4623 | 9492 | 1 |
| `long_600_10000_d680` | 2, coadded | 2 | 1 | 7292 | 10608 | 0 |
| `multi_600_10000_slitmask` | 1 | 9 | 20 | 6035-7191 | 9326-10486 | 8 |
| **Extra** `multi_400_8500_d560` | 13 | 32 | 28 | as above | | 28 |
| extra: `multi_600_5000_d560` | 4 | 19 | 22 | as above | | 22 |
| extra: original `long_400_8500_d560` | 2 | 2 | 1 | as above | | 1 |
| extra: mark4 `long_400_8500_d560` | 3 | 12 | 1 | as above | | 1 |

**Skipped:**

- Cannot reach below 7500 A: `multi_1200_9000_d680_1x2` and mark4
  `multi_1200_9000_d680`. This is from the grating and the central wavelength, for a slit
  at the edge of the mask (`bluest_wavelength`).
- No science frame: `long_300_5000_d560`; original `long_600_7500_d680` (standard only) and
  `long_900_5500_d560` (only EG 5, a standard star, 120 s).
- Four setups were too close to call from the header, so I reduced them. Two do not reach
  7500 A: original `long_600_10000_d460`, and detector 2 of `multi_1200_9000_d680`
  (its other detector, and its 2 unused frames, were not reduced).

**`--extra` needed two corrections for LRIS:**

- One mark4 frame has no central wavelength in its header, and was rejected as another
  configuration. A missing value is now ignored; the grating angle is still compared.
- A comment such as `#badframe` before a file name is now recognized, and printed.

I checked the copied PypeIt files against the originals: only the raw path and the added
frames differ.

**Problems with the data:**

- **Two exposures were taken in twilight and are not night sky.** Original
  `long_1200_7500_d560` (LR.20061121.58034, Sun at -6.6 deg) shows the solar spectrum.
  LR.20051030.56068, the "badframe" of original `long_400_8500_d560` (Sun at -10.7 deg), is
  seven times brighter than the other exposure of that setup. That other one also started
  before the end of the night (Sun at -13.9 deg); its continuum is not pure sky.
- **Wavelengths are off in three long-slit setups**, by comparison with airglow lines
  and Paranal. All three were reduced by `pypeit_test` with the unchanged dev-suite
  files. Offsets in A, from the arc alone and after PypeIt's flexure correction (which is
  included in the `spec2d` wavelengths):

  | Setup | Arc alone | PypeIt's correction | Final |
  |---|---|---|---|
  | `long_1200_7500_d560` | -17.7 | -5.1 (-12.7 pixels) | -22.7 |
  | `long_400_8500_longread` | -2.5 to -2.8 | none | same |
  | original `long_300_5000` | +0.5 to +0.7 | +3.5 (+1.5 pixels) | +3.7 to +3.9 |

  In the first, the true shift is about 44 pixels (the arc was taken eight hours later).
  PypeIt searches only to 20 (`spec_maxshift`), and found a false match. In the second,
  the dev-suite file turns the correction off ("sky is bad. Flexure fails"). In the
  third, the arc is good and the correction itself is wrong; I have not established why.
  Mark4 `long_400_8500_d560`, as a check, improves from +1.0 to -0.4 A.
  The airglow lines give nearly the same shift at 5579 and 6302 A, so they can
  correct all three.
- **Bad slits in `multi_400_8500_d560`:** the arc fits are good, but the wavelength image is
  distorted, probably by the fit of the tilts (from a science frame). Worst are 723 and 927
  on DET01 (3 to 10 A). 511 and 561 on DET01, and 16, 90, 194, 268, 350, 527 and 561 on DET02
  are off by more than 1.2 A somewhere in 5500-7500 A. The other 17 are good to about 1 A.
- Elsewhere the airglow lines agree with Paranal to about 0.9 A or better, except at
  5900-6300 A in original `long_400_8500_d560` (1 to 1.7 A). The
  two 150/7500 setups are good to 1 to 3 A (pixels of 3 and 6 A).
- `long_300_5000` has strong H alpha, which is a nebula at the target and not sky.
- The dev-suite file of mark4 `long_600_10000_d680` coadds its two exposures, so there is
  one sky spectrum for both.
- PypeIt found no object in some exposures, so they have no `spec1d` file:
  `long_1200_7500_d560`, `long_150_7500_d560`, `multi_1200_9000_d680` and the twilight
  "badframe". The sky is in the `spec2d` files.

**The signal is in at least one LRIS exposure.** `long_400_8500_longread` (UT 2018-10-03
13:53, 900 s) has a line at 6705.3 A (corrected for the shift) with an equivalent width of
about 130 A, seven times higher than the OH line at 6865 A. Paranal has nothing like it.

- Weaker excesses at 6695-6703 A are possible in `multi_400_8500_d560` (they seem to change
  from exposure to exposure), `multi_600_5000_d560`, `long_600_7500_d560`,
  `mulit_831_8200_d560` and mark4 `long_400_8500_d560`. They are a few to 10 A wide, and
  blended with OH lines, so this quick comparison cannot confirm them.
- `multi_900_5500_d560` shows no excess.
- The proper search belongs to Sky models prompt #5, to which I added these facts.

#### 2027-01-01 -- Prompt #5: DEIMOS reductions

Code: `maui_wowie/sky_model/run_devsuite.py`. Run as

    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_deimos -t 3 \
        -s 600ZD_M_6500 1200G_M_7750 830G_L_8100 830G_LVM_8400 830G_M_8100_26 \
        830G_M_8500 830G_M_9000_dither 1200G_M_5500 600ZD_tilted
    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_deimos --extra \
        -t 2 -s 600ZD_M_6500 1200G_M_5500 830G_L_8100 830G_M_8100_26 600ZD_tilted \
        830G_M_9000_dither

The two ran at the same time, with five setups in parallel, and took three hours.
PypeIt and the dev suite were not modified.

Output:

- `REDUX_OUT/keck_deimos` (33 GB) and `REDUX_EXTRA/keck_deimos` (30 GB). 879 GB were
  free before.
- `reduction_keck_deimos.ecsv` and `reduction_keck_deimos_extra.ecsv`, and the wavelength
  range of every slit in the same names with `_slits`.
- Logs in `sky_model/logs_deimos/`.

**All 9 setups (12 tests) and all 6 `--extra` runs completed.** "Signal" is the number of
slits that cover 6690-6745 A; alignment boxes are left out.

| Setup | Detectors | Exposures | Time (min) | Slits | Blue end (A) | Red end (A) | Signal |
|---|---|---|---|---|---|---|---|
| `600ZD_M_6500` | all four mosaics | 1 | 132 | 86 | 3525-4753 | 8687-9948 | 86 |
| `1200G_M_7750` | (3,7) | 3, coadded | 65 | 34 | 6224-6652 | 8851-9279 | 34 |
| `830G_L_8100` | (3,7) | 1 | 14 | 1 | 6207 | 10052 | 1 |
| `830G_LVM_8400` | (3,7) | 1 | 13 | 5 | 6500-6509 | 10330-10340 | 5 |
| `830G_M_8100_26` | (2,6) | 1 | 10 | 1 | 6270 | 10106 | 1 |
| `830G_M_8500` | 3 and 7, not as a mosaic | 1 | 60 (twice) | 26 | 6422-7053 | 10251-11430 | 13 |
| `830G_M_9000_dither` | (4,8) | 2, subtracted | 43 | 29 | 6819-7492 | 10616-11306 | 0 |
| `1200G_M_5500` | 2 | 1 | 10 | 13 | 4179-4367 | 5402-5708 | 0 |
| `600ZD_tilted` | (1,5) | 1 | 47 | 21 | 5218-6046 | 10439-11303 | 21 |
| **Extra** `600ZD_M_6500` | as above | 2 | 166 | 86 | | | 86 |
| extra: `1200G_M_5500` | | 8 | 37 | 13 | | | 0 |
| extra: `830G_L_8100` | | 5 | 48 | 1 | | | 1 |
| extra: `830G_M_8100_26` | | 2 | 13 | 1 | | | 1 |
| extra: `600ZD_tilted` | | 2 | 45 | 21 | | | 21 |
| extra: `830G_M_9000_dither` | | 2, not subtracted | 34 | 29 | | | 0 |

Times are from five setups running at once. Mosaics are pairs of a blue and a red detector.

- The dev-suite file of `830G_M_9000_dither` subtracts each exposure from the other, which
  removes the sky. **`--extra` now also reduces such setups without the subtraction.** The
  median sky at 7200-7500 A is 36 to 38 counts there, and +/-2 in the dev-suite version.
- The dev-suite file of `1200G_M_7750` coadds its three exposures, so there is one sky
  spectrum. The last exposure ends with the Sun at -13.3 deg.
- `1200G_M_5500` uses only the blue detector (2), so it never reaches the signal. Its red
  half is on detector 6, which the dev-suite file does not reduce.
- I compared the PypeIt files for `--extra` with the originals: only the raw path, the added
  frames and, for the dither, `comb_id` and `bkg_id` differ.

**Wavelengths** (all slits, against the airglow lines of the HIRES model):

- Good to 0.5 A or better in every slit that could be measured in the eight setups other
  than `1200G_M_5500`. In `830G_M_9000_dither`, 10 of the 29 slits start too close to 7500 A
  to be measured.
- In `1200G_M_5500`, slits 977 and 1825 are off by -38 and +8 A at 5579 A; slit 731 is off by
  about -2.5 A at 5199 A, and slit 493 by -1 to -3 A at 5579 A. Eight of the 13 slits do
  not reach the 5579 A line, so they are checked only with the faint line at 5199 A (good
  to about 1 A).

No exposure was taken in twilight. The Moon was up in `600ZD_tilted` (61% illuminated) and
in `830G_M_8500` (26%). `600ZD_M_6500` starts with the Sun at -13.8 deg.

**First look for the signal** (median of the slits, not the proper search):

- **No signal in `600ZD_M_6500` (2015-10-10, both exposures) and `830G_M_8500`
  (2010-09-13).** These are the first low-resolution exposures without it; it is in all
  32 of LRIS.
- It is in `600ZD_tilted` (6709 A, equivalent width 5 and 4 A), `830G_LVM_8400` (6717 A,
  5 A), `830G_M_8100_26` (6717 A, 3 to 4 A), `830G_L_8100` (6716 A, about 1 A) and
  `1200G_M_7750` (6717 A, about 1 A).
- Near 6717 A the signal is next to [S II] 6718 A. The shape, with a wing to the blue, and
  the weak 6733 A line speak against [S II] alone, but in `830G_M_8100_26` [S II] and
  [N II] are present too.

Also changed: `extract.py` divided by PypeIt's velocity correction, which is 0 when a file
asks for the observatory frame (`830G_M_8500`). It is now ignored in that case.

### Figures

#### 2026-12-27 -- PypeIt-Dev HIRES prompt #1: figure of the lines near 6703 A

Code: `maui_wowie/plots/pypeit_dev_hires_maui.py` (new). Run with
`conda run -n pypeit14 python -m maui_wowie.plots.pypeit_dev_hires_maui`
(about 15 s). It reuses `load_sky` from `plots/sky_order.py`.

Output: `/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires/pypeit_dev_hires_maui.pdf`
(12 pages):

- Page 1: summary, one row per exposure with its UT date and time: all
  narrow lines at 6690-6745 A, likely airglow in gray.
- Pages 2-11: every exposure, by UT night: the 2D sky (wavelength against
  slit position) above the spectrum (log scale), with PypeIt's own sky
  model, the Paranal atlas and ticks of a 1.33 A comb.
- Page 12: the four 1997-05-09 exposures of Q1645+5520, for reference.

Method: order 53, science image minus object model, observatory frame,
vacuum, 0.1 A bins, mean of the slit pixels away from the object with the
top and bottom 10% trimmed. A line must rise 5 times the noise per bin
above the median. It is called airglow if it is within 0.15 A of a Paranal
line and has at most 3 times its contrast. This test is approximate: the
6733.85 A line of 1997-05-09 11:16 is gray but probably is the signal.

Results:

- **23 of the 27 exposures that cover 6703 A have the line, on 7 of 8
  nights.** This replaces "22 of 27, 6 of 8" in Logs/Reduce prompt #2.
  The addition is `J1218+2951` (2016-03-30), which I had called not
  significant: it has lines at 6696.6 and 6703.3 A, each about 5.5 sigma
  and present all along the slit.
- **2005-07-02 (`HS1700`) is the only night without it**, to a limit of
  about 0.003 e-/s/pixel. The faintest main line on another night is 0.0034,
  so a line like the weakest ones would only just have been seen.
- **The spacing is that of May 09.** Mean spacing of neighboring lines,
  where three or more spacings of 1.15-1.5 A were found: 1.33 and 1.34 A
  on May 09, 1.30-1.35 A in 2015 and 2017.
- The comb is not perfectly regular: the lines on the blue side of the
  main line follow 1.33 A, but the gap to the main line does not, and in
  the two exposures with the clearest lines on the red side
  (HI.20151102.28606, HI.20170614.34391) those are spaced by about 1.8 A.
- The brightest lines have a sharp red edge and a tail to the blue.
- PypeIt's sky model, fitted separately, shows the same lines. They run
  the full length of the slit, as airglow does.
- On 1997-05-09 there is no line at 6695-6705 A; the lines are at
  6714-6743 A.

Caveats:

- The wavelengths of `J0306+1853` ECH -0.86 are about 0.25 A too small in
  order 53: the airglow line at 6706.55 A is measured at 6706.27. The
  other `J0306` setup is correct to 0.1 A. They have not been corrected in
  the figure. This setup needs a shift before it is used in the sky model.
- Those two exposures have no object model in this order, so the spectrum
  uses the faintest half of the slit; the object is visible in the 2D
  panels.
- Three exposures (2015-11-02, ECH 0.88) do not cover below 6707.7 A.
- The two original-detector setups of q0913p0715 are not shown; they stop
  short of these wavelengths. Standard stars are not used.
- The weakest dots on page 1 (contrast below about 0.5) are not all real.
  The one of `HS1700` at 6726.5 A is a 10% bump in a bright continuum.

### Sky models

#### 2026-12-28 -- Search for the comb over 5000-7500 A (Q&A/Figures question 3), and prompts updated

Read your answers in Q&A/Figures. Adopted the masking approach of
question 2, ran the search of question 3, and updated the prompts that
have not been executed.

**Search.** Code: `maui_wowie/sky_model/search_comb.py` (new). Run with
`conda run -n pypeit14 python -m maui_wowie.sky_model.search_comb` (about
half a minute). Output:
`/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires/comb_search.ecsv`,
7532 lines found in 37 exposures (30 mosaic, 3 original detector, and the
four of 1997-05-09), with flags for airglow and comb. It searches every
order for lines above 5 sigma, matches them to Paranal, and looks for runs
of three or more other lines spaced by 1.33 +/- 0.10 A.

- **The comb is only in order 53**, at 6696-6705 A in the dev-suite data and
  6714-6741 A on 1997-05-09. The `comb` flag needs three teeth in a row, so
  it is set in 8 of the dev-suite exposures; the other exposures with the
  signal show fewer teeth.
- **No other line behaves like the signal.** Two others are absent or weak
  in Paranal and real:
    - 7034.35 A, in 8 exposures on 3 nights (2014-10-15, 2015-11-02,
      2017-06-14). It fills the slit, varies by more than 10 times in
      contrast, and matches Ne I (7034.35 A in vacuum), so it is probably
      a neon lamp.
    - 5462.27 A, in 8 exposures on the same 3 nights: matches Hg I, at
      about half the continuum; Paranal has a weaker line there.
- What remains is single-exposure spikes and bad data. The two spikes I
  looked at in 2D (7077.55 A on 2015-11-02; 7186.45 A on 2016-03-30) cover
  only part of the slit.
- **The wavelengths of `J0306+1853` ECH -0.86 are too small by 0.2 to 0.3 A
  in nearly every order**, in both exposures, not just in order 53 as I
  reported before. The other setups agree with Paranal to 0.1 A.
- Limits: gaps between orders and detectors are not searched, and a faint
  comb among bright airglow lines, or one with another spacing, could be
  missed. The wavelengths covered are in the table's metadata.

**Prompts updated** (executed prompts were not changed):

- Reduce #3: `Ech_1x1` dropped (standards only).
- Reduce #4, #5: add the unused science frames with `--extra`; skip setups
  without science frames.
- Sky models, introduction: what we know about the signal, and which
  reductions to use.
- Sky models #1: tests one setup with and one without the signal; corrects
  the statement about the heliocentric correction; adds the wavelength
  offset and the slit-coverage cut.
- Sky models #2: new step that masks the signal in each exposure.
- Sky models #3: adds the combined 8-night model and the fill from `HS1700`.
- Sky models #4-#7: look for the signal in each instrument, mask it, and
  report where it was found.

Choices of mine to check: at least 0.4 A masked on each side of a line;
"fewer than three unmasked exposures" as the limit for using `HS1700`; and
filling the ESI, LRIS and DEIMOS models from the HIRES model where the
signal cannot be avoided.

#### 2026-12-28 -- Prompt #1: extraction code, tested on two HIRES setups

Code:

- `maui_wowie/sky_model/extract.py` (new). Run with
  `conda run -n pypeit14 python -m maui_wowie.sky_model.extract` (17 s;
  `-s` selects setups, or `-s all`).
- `maui_wowie/plots/sky_extract_hires.py` (new) makes the figure.
- `find_exposures`, `koa_id`, `rectify`, `continuum`, `load_contrast` and
  `wave_offset` moved into `extract.py`; the two older scripts import them.
  Their output does not change: the figure script measures the same lines,
  and `comb_search.ecsv` agrees to 1 part in 10^14.

Output, in `/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires/`:

- `exposures/sky_<KOAID>.fits`, 8 files. `SPEC` has one row per order and
  wavelength bin (0.03 A, one grid for all orders); `ORDERS` has one row per
  order. The columns are described at the top of `extract.py`. Units are
  electrons per second per pixel; use `SKY` (the data), not `SKYMODEL`.
- `sky_extract_order53.pdf`: order 53 at 6690-6750 A, one page per setup.

How it differs from the prompt or from the earlier scripts:

- **Ends of the slit.** In the red orders the sky drops by up to half in the
  last 10% of the slit. This made the data up to 13% too low compared with
  the PypeIt sky model. Slit positions where the sky differs by more than
  10% are now left out, order by order.
- **Orders without an object model** use the object position of the
  neighboring orders. With this, `J0306` ECH -0.86 order 53 is usable, and
  its sky model agrees with the data to 5%.
- **Wavelength offsets** are measured in each order and corrected above
  0.01 A if significant; orders with too few lines are interpolated from
  their neighbors. `J0306` ECH -0.86 is a constant velocity offset of about
  -12 km/s.
- **Paranal is not convolved to the HIRES resolution**, because its lines
  (0.18 A at 6700 A) are broader than those of both setups (0.13-0.14 A).
- **The atlas has 11 instrumental ghosts**, one per order of the
  spectrograph that made it, at 6088 to 6766 A, including 6690-6692 A. They
  are left out.

Checks:

- [O I], Na D2 and OH lines are within 0.02 A of their vacuum wavelengths in
  the 8 exposures.
- `SIGMA` agrees with the scatter between adjacent bins to 10% in 154 of the
  172 orders, and to 18% in all of them.
- The sky model and the data agree to 5% in every order but one (order 65 of
  two `J0100` exposures).
- The lines near 6703 A have the wavelengths and heights of `comb_search`.
- Also run, into a scratch folder, on `J0306`, `J1723`, `J0100_H204Hr`
  (15 exposures) and `J1218`. All completed, with no NaN in any file.
  `SKYMODEL` is off by more than 5% in one or two orders of six of the 15.

Results:

- **`HS1700+6416` is not free of the signal, as I had reported.** Its first
  three exposures (07:20, 08:01, 08:42 UT) have a line at 6726.5 A, at 7 to 9
  sigma and about 10% of the continuum. It is present along the slit and
  gone at 09:23 UT (0.5 sigma), and Paranal has no line there. I had
  dismissed it as a bump in the continuum. It is a single line, not a comb,
  within the range of the lines of 1997-05-09. If it is the signal, then
  26 of the 27 exposures and all 8 nights have it. `HS1700` is still usable
  at 6695-6713 A, where it shows no line.
- **The bright continuum of `HS1700` is mostly not light from the sky.** The
  atmospheric B band (6870-6876 A) is 2-5% deep in it, against 18% in the
  spectrum of the quasar. Its airglow lines have normal strengths. Stray
  light or detector glow would explain this; I have not found the source.

Limits:

- Isolated bad pixels or cosmic rays can remain in single bins, e.g.,
  6716.80 A in HI.20050702.31351; `SKYMODEL` does not have it.
- The airglow in order 53 is below the noise in `HS1700`, so the comparison
  with Paranal there says little.
- `J1218`: the object fills the slit. Orders 64-66 are lost (67 was rejected
  by PypeIt), and the sky of the others may contain object light;
  `OBJ_LIMIT` and `SLITFRAC` record this.

I also corrected the statements about `HS1700` and Paranal in the
introduction of Prompts/Sky models. Stopped here so that you can judge the
result; the other setups have not been extracted into the data folder.

#### 2026-12-30 -- Prompt #2: mask of the signal, stitched HIRES orders

Read your answer in Q&A/Sky models: the 6726.5 A line of `HS1700` is masked,
and marked `doubtful` in the table of lines.

**Extraction of all exposures.** `extract.py` now runs on every setup: 37
exposures (30 mosaic, 3 original detector, 4 of 1997-05-09), in half a minute.
The airglow lines are within about 0.02 A of Paranal, also for the original
detector.

**Mask.** Code: `maui_wowie/sky_model/signal_mask.py` and
`maui_wowie/plots/signal_mask_hires.py` (new). In
`/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires/`:

- `exposures/sky_<KOAID>.fits`: new column `SIGNAL`, separate from `MASK`.
- `signal_lines.ecsv`: the 218 lines masked, with UT date and time.
- `signal_mask.pdf`: one panel for each of the 34 exposures with data at
  6690-6745 A, **for you to check**.

A line is masked if it is above 5 sigma (3.5 sigma within 6 A of a strong
line), out to where it meets the continuum and at least 0.4 A on each side.
After masking, the average of all mosaic exposures has only known airglow
left (6700.9, 6701.1, 6705.9, 6706.5, 6741.5 and 6741.9 A) above 0.4e-3
e-/s/pixel. The three `J0100_H237Hr` ECH 0.88 exposures have no line, but they
have no data at 6693-6708 A. Some faint, broad lines are uncertain, e.g.,
6726.8 A in HI.20151214.23651.

**Stitching.** Code: `maui_wowie/sky_model/stitch.py` and
`maui_wowie/plots/stitch_hires.py` (new). Output: `stitched/sky_<KOAID>.fits`
(37 files; the columns are described in the module) and
`stitched_HI.20170614.34391.pdf`. Run with
`conda run -n pypeit14 python -m maui_wowie.sky_model.stitch` (15 seconds).
Differences from the prompt:

- **The blaze comes from the raw flat, not from PypeIt's model of it.** The
  model is missing in four setups and has spikes at the detector gaps. I fit a
  smooth curve to the raw flat of each order (scatter 0.3 to 1.6%). The quasars
  of `HS1700` and `J1218` agree between adjacent orders to about 5% with it.
- **I subtract the background between the orders first.** It does not follow
  the blaze, so dividing by the blaze made adjacent orders disagree. It is
  0.1-1e-3 e-/s/pixel in most mosaic exposures, 1.5-3e-3 with the original
  detector, and 20e-3 in `HS1700`, where it is 97% of the continuum. That
  explains the bright continuum of `HS1700` (its origin in the detector or the
  instrument is still unknown). `BKG` holds what was subtracted.
- **The outer 10% is kept but flagged** (`MASK` = 2) where no other order covers
  the wavelength.
- Single empty bins, where the bins are narrower than the pixels, are filled
  from their neighbors and flagged (`INTERP`): 3% of the bins of `J1723`, 1% or
  less elsewhere.
- The bins are 0.03 A wide (0.04 A for the original detector, 0.05 A for
  `J1723`).

**Where the blaze division is a problem.**

- No pixel flats, so not flat-fielded by PypeIt: `J0100_H204Hr` ECH -0.82,
  `J0306` ECH 0.72, `J1218` and `J1723` ECH -0.15. Their blaze could still be
  measured from the slit-illumination flats, but pixel-to-pixel variations
  remain.
- 1997-05-09: PypeIt did not flat-field orders 52 and 53 (53 holds the
  signal). The blaze itself is fine there.
- The flat drops to nothing at the blue edge of the detector: parts of
  `J0100_H237Hr` ECH -0.91 order 65 and ECH 0.88 order 66, `J0100_N255Hr`
  order 67, `J0306` ECH -0.86 order 68. The bins with a blaze below 5% of the
  peak are masked. The last few Angstroms at the red end of most orders are lost
  for the same reason.
- `J1218`: orders 64-67 are missing (see prompt #1).

**How well the orders match.** Ratio of adjacent orders in their overlap
(`JOIN` in the files), blueward of about 6200 A, where they overlap:

| Setup | Median ratio | Range |
|---|---|---|
| `J1723` (6 exposures) | 0.95-1.03 | 0.90-1.08 |
| `J0306` ECH -0.86 | 0.88, 1.16 | 0.54-1.33 |
| `J0100_N255Hr` | 0.70-0.78 | 0.61-0.84 |
| `J0100_H237Hr` ECH -0.91 | 0.56-0.90 | 0.29-0.98 |
| `J0100_H237Hr` ECH 0.88 | 0.24-0.60 | 0.17-0.71 |
| `J0100_H204Hr` | 0.56-0.71 | 0.27-0.82 |
| `J0306` ECH 0.72 | 0.51-0.53 | 0.41-0.65 |
| `J1218` | 0.30 | 0.19-0.39 |
| `HS1700` | 0.25-0.79 | 0.00-5.60 |

- Only `J1723` has a reliable continuum. In the others the sky at the ends of
  the orders is so faint that small errors of the background matter, so the
  continuum can have waves of the length of an order. **The lines are not affected.**
- In `HS1700` the continuum left after the subtraction is not usable.
- For `J0100_N255Hr` and `J0306`, the gaps between the orders blueward of about
  6000 A are too narrow, and the background is that of the nearest wider gap
  (`BKG_LOCAL` is False).
- The original detector has no usable overlaps, so the match is not tested.

**Exposures that lose the range of the signal (6695-6713 A).** There,
order 53 starts at 6700-6708 A and order 54 ends before 6693 A:

| Setup | Exposures | Only in the outer 10% | No data |
|---|---|---|---|
| `J0100_N255Hr` ECH 0.74 | HI.20141015.42110, .45209, .48254 | 6701.5-6713.0 | 6690-6701.5 |
| `J0100_H204Hr` ECH 0.75 | HI.20151214.23651, .26105, HI.20151215.31541 | 6701.8-6713.3 | 6690-6701.8 |
| `J0306` ECH 0.72 | HI.20171027.46862, .49615 | 6700.4-6712.0 | 6690-6700.4 |
| `J0100_H237Hr` ECH 0.88 | HI.20151102.21149, .24809, .37180 | 6707.7-6719.2 | 6692.7-6707.7 |

- In the first three, every line near 6703 A is in the outer 10%. The lines
  are in the files, with `MASK` = 2.
- The other setups of the mosaic lose nothing at 6695-6713 A. The three
  original-detector exposures of the dev suite stop near 6000 A.
- With `MASK` = 0 only and without `HS1700`, 8 of the 275 bins of 0.2 A at
  6690-6745 A have fewer than three exposures without the signal, all between
  6697.5 and 6703.7 A. Only these need the fill from `HS1700` in prompt #3.

Checks: no NaN; no masked signal bin was lost; [O I] 5578.9 A is within 0.05 A
in all but one exposure that covers it (0.08 A). I added four facts about the
files to prompt #3 (grid, masks, 1997-05-09), and a question in Q&A/Sky models.
Nothing in PypeIt or the dev suite was changed.

#### 2026-12-30 -- Prompt #3: HIRES sky models

Not run before, and needed by prompt #4, so I did it first, as written. Read your
answer in Q&A/Sky models: the background subtraction is kept.

Code: `maui_wowie/sky_model/combine.py` and `maui_wowie/plots/sky_models_hires.py`
(new); `search_comb.py --models` searches the models (its search of the exposures
gives the same lines as before). Run with
`conda run -n pypeit14 python -m maui_wowie.sky_model.combine keck_hires` (5 s).

Output, in `/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires/`:

- `models/sky_model_<setup>.fits` (13 setups) and `models/sky_model_combined.fits`.
  Images: `FLUX`, `WAVELENGTH`, `SIGMA`, `CONTINUUM`, `P16`, `P84`, `NEXP`,
  `NNIGHT`, `PARANAL` and `FLAGS`; the bits are in the header of `FLAGS`. The
  exposures used are in the table `EXPOSURES`.
- `model_lines.ecsv`: the lines found in the models.
- `sky_models_signal.pdf`: the comparison at 6690-6750 A.

**Result: no model has a line at 6690-6745 A that is not in Paranal, and no
comb there.**

The combined model has R = 35000, 0.03 A bins, 30 exposures of 8 nights, and
covers all of 5000-7500 A. It is per square arcsecond. Only 1.3 A, between
6697.4 and 6703.8 A, had to be filled in from `HS1700`.

| Setup | R | Exposures | Nights | Coverage | Filled (A) |
|---|---|---|---|---|---|
| `HS1700` | 51500 | 4 | 1 | 94% | - |
| `J0100_H204Hr` ECH -0.82 | 47400 | 2 | 1 | 68% | 16.4 |
| `J0100_H204Hr` ECH 0.75 | 53400 | 3 | 2 | 64% | 3.5 |
| `J0100_H237Hr` ECH -0.91 | 46800 | 4 | 1 | 77% | 10.1 |
| `J0100_H237Hr` ECH 0.88 | 53800 | 3 | 1 | 75% | - |
| `J0100_N255Hr` ECH 0.74 | 52800 | 3 | 1 | 80% | 3.3 |
| `J0306` ECH -0.86 | 46500 | 2 | 1 | 87% | 13.5 |
| `J0306` ECH 0.72 | 52100 | 2 | 1 | 77% | 3.4 |
| `J1218` | 35300 | 1 | 1 | 78% | 2.4 |
| `J1723` ECH -0.15 | 39000 | 4 | 1 | 94% | 12.4 |
| `J1723` ECH 0.08 | 39700 | 2 | 1 | 94% | 16.7 |
| `q0913` ECH 0.29 | 50300 | 2 | 1 | 39% | - |
| `q0913` ECH 0.00 | 38300 | 1 | 1 | 33% | - |

Choices of mine:

- The model is the median of the continua plus the median of the lines above
  them. A median of the spectra has steps where the number of exposures changes.
- In the combined model every setup has the same weight, apart from its noise.
  The continuum leaves out `HS1700` (nearly all background) and `J1218` (the
  object fills the slit).
- The lines filled in are scaled to the OH lines of the model at 6600-6950 A.

**The three original-detector exposures can be added, but I did not.** Their
wavelengths and resolution are good enough, after scaling the lines by about 0.3
(lower throughput). They only reach 6074 and 5885 A, add 2 nights to 3 at
5000-5500 A, change the bright lines by 0.3% (median) and do not lower the noise.
`--original` adds them.

Other lines that Paranal lacks: Hg I 5462.3 and Ne I 7034.3 A (flagged `LAMP`), and
about 50 faint ones in the combined model, at 10-25% of the continuum, below what
the atlas shows. The lines at 6088.6, 6277.3 and 6546.9 A are inside ghosts of the
atlas, so they cannot be compared.

Limits:

- The bumps of `HS1700` at 6702.9 and 6703.7 A are probably not real; see Q&A.
  (No longer in the models; see the 2026-12-31 entry.)
- The continuum of the setups other than `J1723` is uncertain (see prompt #2);
  it is negative in 12% of the bins of `HS1700` and 18% of `J1218`.
- `J0306` ECH 0.72 has false lines at 6832-6838 A, in the outer part of an order.

#### 2026-12-30 -- Prompt #4: ESI sky models

Read your answer in Q&A/Reduce: WR 104 and WR 125 are left out. That leaves six
exposures of three nights.

Code: `extract.py` and `stitch.py` now have `--spectrograph keck_esi` (the 37
HIRES files come out identical), and `combine.py` takes `keck_esi`. New:
`maui_wowie/sky_model/excess.py` and `maui_wowie/plots/sky_models_esi.py`. To
repeat, run `extract`, `excess`, `stitch` and `combine` in this order.

Output, in `/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_esi/`:
`exposures/`, `stitched/`, `models/sky_model_<setup>.fits`,
`signal_regions.ecsv`, `model_lines.ecsv` and `sky_models_signal.pdf`.

**All six exposures show an excess over the HIRES model at 6690-6745 A:**

| UT | Target | Strongest (A) | Masked (A) | Equivalent width (A) | S/N |
|---|---|---|---|---|---|
| 2021-04-04 06:49 | DCLS1030 | 6717.9 | 6703.8-6727.0 | 13.0 | 70 |
| 2021-04-04 07:00 | DCLS1030 | 6716.4 | 6704.3-6725.8 | 11.0 | 71 |
| 2021-04-04 07:11 | DCLS1030 | 6716.1 | 6704.5-6725.8 | 11.4 | 61 |
| 2021-05-03 11:13 | J1500 | 6723.4 | 6719.0-6730.0 | 0.5 | 14 |
| 2021-05-03 12:55 | J1650 | 6723.1 | 6714.8-6735.5 | 1.4 | 29 |
| 2021-06-05 11:54 | WR 98a | 6723.1 | 6712.5-6734.8 | 5.1 | 41 |

- These replace the rough widths in Logs/Reduce, prompt #3. The value for WR 98a
  is without [S II] (1.2 A).
- J1650 also has a weak excess at 6717.6 A (0.14 A, included above). With the bump
  at 6732 A, it is more likely diffuse [S II] than the signal. J1500 has the same
  bumps, and Paranal has a similar pair at 6719 and 6733.5 A.

**The models.** All cover 5000-7500 A in 0.25 A bins:

| Setup | R | FWHM at 6700 A | Exposures | Nights | Filled from HIRES |
|---|---|---|---|---|---|
| `1arc_1x1` | 4230 | 1.58 A | 3 | 1 | 6704.5-6725.8 A |
| `75arc_1x1` | 6060 | 1.11 A | 2 | 1 | 6719.0-6730.0 A |
| `50arc_1x1` | 8770 | 0.76 A | 1 | 1 | 6712.5-6734.8 A, and nebular lines |

- **`75arc_1x1` and `50arc_1x1` come from fewer than three exposures** (`FEWEXP` in
  the header, `FEW` in `FLAGS`).
- No model has a line at 6690-6745 A that is not in Paranal.
- `75arc_1x1` rests on J1500 alone at 6714.8-6719.0 and 6730.0-6735.5 A.
- In WR 98a, H alpha, [N II], [S II] and [O III] 5008 A are masked too, and flagged
  `NEBULAR`.

Differences from HIRES:

- **The background between the orders is not subtracted.** PypeIt already
  subtracts scattered light for ESI. What is left between the orders is several
  times brighter than what is left in them; subtracting it made orders 9 and 8
  disagree by a factor of 5.
- **Orders are used only where their blaze is above 35% of the peak.** The orders
  overlap, so nothing is lost. They now agree to 14% in `1arc_1x1` and
  `75arc_1x1`, and to 27% in WR 98a.
- The bins are 0.25 A wide and the continuum is measured over 40 A.

Limits:

- **The continuum of the ESI models is uncertain by 20-50%.** Some additive light
  is left; I estimate it from the overlap of orders 10 and 9 as 20% of the peak
  continuum in `1arc_1x1`, 35% in `75arc_1x1` and 50% in `50arc_1x1`.
- A single exposure cannot reject cosmic rays. The `50arc_1x1` model has one at
  5667.1 A, and there may be fainter ones.
- The wavelength offsets, up to 0.17 A, are corrected order by order.

Checks: no NaN in any file, and the FITS files pass verification. PypeIt and the
dev suite were not changed.

#### 2026-12-31 -- Filled bins of the HIRES models now from Paranal

Followed your answer to Q&A/Sky models question 3. This replaces the statements
above that bins are filled in from `HS1700`.

- `combine.py` fills the HIRES models with the lines of the Paranal atlas (without
  its ghosts), at the resolution of the model and scaled to its airglow lines at
  6600-6950 A. The flag is still `FILLED`. `NEXP` and `NNIGHT` are 0 in these bins,
  and `SIGMA` is the scatter between the model and the scaled atlas.
- The same bins are filled as before, 1.3 A in the combined model. The one addition is
  0.8 A at 6726.1-6726.9 A in the model of `HS1700` itself, which was left as it was.
- In the combined model, bins where the only exposures left are those of `HS1700`
  are still filled. Otherwise its bumps would stay in.
- The bumps at 6702.9 and 6703.7 A are gone. No bin outside the filled ones changed.
- The atlas has R = 37000, so the filled lines are slightly too broad in the setups
  with a higher resolution.
- I reran the ESI search, stitching and models on the new HIRES model. The masks are
  the same, the equivalent widths change by less than 1%, and the filled bins by less
  than 1% of the bright lines.
- No model has a line at 6690-6745 A that is not in Paranal. Both
  `sky_models_signal.pdf` and both `model_lines.ecsv` are updated.
- Side effect: Paranal has broad features at 6715-6720 and 6731-6734 A that are
  several times weaker in the combined HIRES model (perhaps diffuse [S II]). The
  combined and ESI models are not affected. In the setups `J0100_H204Hr` ECH -0.82 and
  `J1723` ECH 0.08, the filled bins reach 6718.5 and 6718.3 A and include the edge of
  the first feature (up to 0.10 and 0.05 e-/s/A/arcsec2).

#### 2027-01-01 -- Prompt #5: LRIS red sky models

**Result: 15 sky models, and the signal is in every one of the 32 LRIS red
exposures.** It is masked in all of them and filled in from the combined HIRES
model. No model has an excess left at 6675-6745 A.

Code:

- `maui_wowie/sky_model/multislit.py` (new; 50 s). Extracts every slit, corrects the
  wavelengths, takes the median over the slits, measures the resolution from the
  airglow, and masks the signal.
- `combine.py keck_lris_red` makes the models. `search_comb.py --models
  --spectrograph keck_lris_red` lists their lines.
- `maui_wowie/plots/sky_models_lris.py` (new) makes the figure.
- `extract.py`: the edges of the slits now follow PypeIt's spatial flexure (up to 13
  pixels in LRIS). I reran HIRES and ESI through extraction, stitching and models:
  all files are identical to the existing ones.

Products in `/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_lris_red/`:
`exposures/`, `stitched/`, `models/`, `signal_regions.ecsv`, `model_lines.ecsv` and
`sky_models_signal.pdf` (start with this one).

| Model | R at 6700 A | FWHM | Exposures | Range | Filled in (A) |
|---|---|---|---|---|---|
| `long_1200_7500_d560` | 4188 | 1.6 A | 1 | 5505-7157 A | 6694-6716 |
| `long_150_7500_d560` | 389 | 17.2 A | 1 | 5002-7498 A | 6652-6780 |
| `long_400_8500_longread` | 971 | 6.9 A | 1 | 5431-7499 A | 6670-6757 |
| `long_600_7500_d560` | 1887 | 3.6 A | 1 | 5548-7498 A | 6689-6713 |
| `mark4_long_400_8500_d560` | 1044 | 6.4 A | 3 | 5001-7499 A | 6541-6565, 6674-6730 |
| `mark4_multi_600_10000_slitmask` | 1492 | 4.5 A | 1 | 6036-7498 A | 6545-6561, 6689-6708 |
| `mulit_831_8200_d560` | 2334 | 2.9 A | 1 | 6461-7500 A | 6559-6570, 6580-6591, 6688-6724 |
| `multi_400_8500_d560` | 967 | 6.9 A | 13 | 5001-7497 A | 6681-6720 |
| `multi_600_5000_d560` | 1444 | 4.6 A | 4 | 5002-7498 A | 5002-5017, 5868-5886, 6556-6574, 6577-6594, 6684-6756 |
| `multi_900_5500_d560` | 2087 | 3.2 A | 1 | 5238-7499 A | 6673-6688, 6691-6726 |
| `orig_long_150_7500_d500` | 349 | 19.2 A | 1 | 5002-7494 A | 6630-6798 |
| `orig_long_300_5000` | 761 | 8.8 A | 1 | 5006-7498 A | 5860-5893, 6533-6601, 6662-6756 |
| `orig_long_400_8500_d560` | 726 | 9.2 A | 1 | 5572-7499 A | 6681-6716 |
| `orig_long_831_8200_d460` | 1948 | 3.4 A | 1 | 5074-6944 A | 6669-6737 |
| `orig_multi_600_5000_d500` | 1062 | 6.3 A | 1 | 5001-7480 A | 6690-6761 |

All models are from a single night. Only `multi_400_8500_d560` (13),
`multi_600_5000_d560` (4) and `mark4_long_400_8500_d560` (3) have three or more
exposures; the other 12 have one. The names of the two older and newer detectors
start with `orig_` and `mark4_`, because the folders share names.

The signal:

- **It fills every slit** that was checked, in all masks, so the median over the slits
  does not remove it.
- **Its strength varies a lot.** The equivalent width is 1 A (2005-10-30, in twilight)
  to 142 A (2018-10-03 13:53 UT, 20 times the continuum); most are 5 to 20 A.
- **It drifts.** On 2017-03-20 its center moves from 6696 to 6702 A between 06:25 and
  09:07 UT, in 11 exposures of one mask.
- **It depends on the position of the slit.** At 08:36 UT that night, slits with 6700 A
  on detector rows 560-1020 have 14 to 16 A (one has 10 A), those on rows 1120-1180 have
  8 to 10 A, and those on rows 1240-1440 have 4 to 7 A. At 06:25 UT the same slits have
  12 to 21 A. Light from the sky should not do this, which suggests light inside
  the telescope or the instrument.
- There are often weaker components at 6680-6683 and 6719 A. I therefore search from
  6675 A, and not from 6690 A as for HIRES.

The sky spectrum in PypeIt (`sky_LRISr_600_7500_5460_7950.fits`):

- **It has the signal too**, at 6702 and 6721 A, with an equivalent width of 20 A.
- The continuum agrees in shape with `long_600_7500_d560`. Relative to the
  continuum the airglow lines of our model are weaker, as expected for another night
  (model / archive: median 0.78, 16-84% 0.58-0.92, over all bins).
- Its resolution is 4.5 A, against 3.6 A in our model.

Wavelengths: corrected slit by slit, by -22.8 A in `long_1200_7500_d560`, -2.8 A in
`long_400_8500_longread`, +3.4 A in `orig_long_300_5000`, and less than 1.2 A elsewhere.
The listed slits of `multi_400_8500_d560` are left out. One of 19 slits of
`mulit_831_8200_d560` was rejected by the code.

Choices:

- Wherever all exposures have the signal, the lines come from HIRES and the level from
  the sky at 6610-6820 A next to it. This agrees with a separate fit to the spectrum
  within 3% of the continuum, except for `long_1200_7500_d560` (5%) and
  `mark4_multi_600_10000_slitmask` (10%).
- The lines of nebulae are masked in `LR.20061029.52010`, the four exposures of
  2018-12-06, and `LR.20160905.28862`. At 6719 A, [S II] and the signal
  overlap, so the label there is uncertain. The bins are masked either way.
- The area of a pixel on the sky (`PIXAREA`) is only known for the long slits; it is 0
  for the masks, whose slit widths are not in the headers.

Limits:

- `orig_long_400_8500_d560` was taken in twilight, and its continuum is not that of the
  night sky. A bump of about 5% at 6722 A is left in it.
- `mark4_multi_600_10000_slitmask` is below the cutoff of its dichroic (6800 A), and has
  only 2 to 8 slits at 6250-6700 A. The spikes at 6266 and 6426 A are probably cosmic
  rays.
- `orig_long_831_8200_d460` has a strong line at 5942.6 A that is not airglow, perhaps
  also a cosmic ray, and strong H alpha.
- `multi_900_5500_d560`, `orig_long_150_7500_d500` and `orig_long_300_5000` have the
  Ne I lamp line at 7034 A. It is flagged `LAMP`, not removed.
- In the two 150-line models the filled range is 130-170 A wide.

Checks: no NaN in any file, the FITS files pass verification, and P16 <= P84. PypeIt and
the dev suite were not changed.

#### 2027-01-01 -- Answers to Q&A/Sky models questions 4 and 5

- **The 6553 A feature is masked** in the four Mark4 exposures and filled in from HIRES
  (6541-6565 A in `mark4_long_400_8500_d560`, 6545-6561 A in
  `mark4_multi_600_10000_slitmask`). It has its own column `UNKNOWN` in `stitched/` and
  `kind` = `unknown` in `signal_regions.ecsv`, so that it is not counted as the signal.
  Its equivalent width is 2, 4 and 15 A on 2021-10-11 and 14 A on 2023-04-17.
- **A fix: the filled lines of `mark4_multi_600_10000_slitmask` were too strong**, also
  at 6689-6708 A in the first version of this model. Below 6800 A the dichroic cuts the
  light, and the fill was scaled to the bright lines above it. It is now scaled to the
  lines at 6600-6820 A.
- In all LRIS models, bins filled at 6480-6610 A are now scaled to the lines in that
  range. This changes the H alpha and [N II] bins of `mulit_831_8200_d560`,
  `multi_600_5000_d560` and `orig_long_300_5000` slightly. The other 10 LRIS models,
  and those of HIRES and ESI, are unchanged.
- The message to the PypeIt team is now part of prompt #7. PypeIt is not changed, and
  nothing was sent.
