# Third-party notices

Basstra's original source code is covered by the project's `LICENSE` file.
No third-party source code, recordings, samples or impulse responses are
included in this repository.

Basstra's engine is forked from the six-string engine of Electry 2.11.4
(<https://github.com/protocodus/virtual-instrument-electry>, commit
`f39d44e`). Comments that cite measurements, tools or documents name
Electry's sources and Electry's repository at that commit.

## Measurement data

The bass is measured against IDMT-SMT-Bass (J. Abeßer et al., Fraunhofer
IDMT, version 1.1, 2011; Zenodo, doi:10.5281/zenodo.7188892),
provided under the Creative Commons Attribution-ShareAlike 4.0 International
License. Its recordings are fetched for analysis and are not part of this
repository; the analysis tools in `Tools/idmt/` read them. Guitar
measurements cited beside the code are Electry's, read from IDMT-SMT-Guitar.

## Physical-modelling research attribution

Basstra's string, player-interaction and pickup structures follow published
research. No source code from these works is included; the engine is an
independent implementation:

- M. Karjalainen, V. Välimäki, and T. Tolonen, *Plucked-String Models: From
  the Karplus-Strong Algorithm to Digital Waveguides and Beyond*, Computer
  Music Journal 22(3), 1998.
- T. Tolonen, V. Välimäki, and M. Karjalainen, *Modeling of tension
  modulation nonlinearity in plucked strings*, IEEE Transactions on Speech
  and Audio Processing 8(3), 2000.
- J. Rauhala and V. Välimäki, *Dispersion modeling in waveguide piano
  synthesis using tunable allpass filters*, DAFx 2006; J. S. Abel and
  J. O. Smith, *Robust Design of Very High-Order Allpass Dispersion
  Filters*, DAFx 2006.
- R. C. D. Paiva, J. Pakarinen, and V. Välimäki, *Acoustics and Modeling of
  Pickups*, Journal of the Audio Engineering Society 60(10), 2012.
- G. Evangelista and F. Eckerholm, *Player-Instrument Interaction Models for
  Digital Waveguide Synthesis of Guitar: Touch and Collisions*, IEEE
  Transactions on Audio, Speech, and Language Processing 18(4), 2010;
  F. G. Germain and G. Evangelista, *Synthesis of guitar by digital
  waveguides: Modeling the plectrum in the physical interaction of the
  player with the instrument*, IEEE WASPAA 2009.
- S. Bilbao and A. Torin, *Numerical Modeling and Sound Synthesis for
  Articulated String/Fretboard Interactions*, Journal of the Audio
  Engineering Society 63(5), 2015.
- H. Fleischer (with T. Zwicker), dead-spot studies of electric guitars and
  basses relating neck conductance to string decay.
- J. Pakarinen, T. Puputti, and V. Välimäki, *Virtual Slide Guitar*,
  Computer Music Journal 32(3), 2008.
- N. H. Fletcher and T. D. Rossing, *The Physics of Musical Instruments*,
  Springer (stiff-string inharmonicity).
- M. Zollner, *Physik der Elektrogitarre* (Physics of the Electric Guitar),
  Regensburg, 2014: the pickup, string and circuit measurements cited beside
  the code.

"Fender", "Precision Bass", "Jazz Bass", "Stratocaster", "Telecaster",
"Music Man", "StingRay" and "Höfner" are trademarks of their respective
owners. Basstra uses these names only in its documents and source comments to
identify the instruments its models are measured against; no affiliation or
endorsement is claimed.
