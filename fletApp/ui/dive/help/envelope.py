"""Help texts of the Results → Isotopic envelopes tab."""

from ui.dive.help._words import MEAN, READ, WATCH, WHAT

HELP = {
    "envelope.panel": {"title": "Predicted isotopic envelope", "body": f"""
{WHAT}
What the mass spectrum of one peptide should look like at each labelling time, according to the fit. A peptide does
not appear at one mass but as a cluster of peaks (its **isotopic envelope**), because of natural heavy isotopes
(¹³C and others). As the peptide takes up deuterium, the envelope moves to higher m/z and changes shape.

The prediction takes the fitted ln P of each residue in the peptide, gives every exchangeable amide its own chance
of being deuterated at that time, and combines these with the peptide's natural isotope pattern.

{READ}
- **Peptide**: which peptide. **Charge**: the charge state, which sets the m/z spacing (1/charge between peaks).
- **Display**: **Stacked by exposure** (one envelope per labelling time, earliest at the bottom) or **Overlaid**.
- **x axis**: m/z. Intensities are relative (100 % = the highest peak).
- The caption gives the peptide, its number of exchangeable amides and the excluded first amide(s).
- Hover for m/z, intensity and the centroid. **show tables** lists the centroid m/z and mean number of deuterons per
  time.

{MEAN}
- Compare with your measured spectra at the same times.
- **Measured envelope moves and broadens like the prediction**: the usual, uncorrelated exchange (EX2), as the model
  assumes.
- **Measured envelope splits into two populations** (a light and a heavy one) while the prediction does not:
  correlated exchange (EX1), where a whole region unfolds and exchanges at once. The model does not describe this,
  and its protection factors for that region should be read with care.

{WATCH}
- The prediction assumes every amide exchanges independently (EX2), so it never splits into two populations itself.
- The centroid (average mass) alone cannot tell EX1 from EX2; the envelope's shape can.
"""},
}
