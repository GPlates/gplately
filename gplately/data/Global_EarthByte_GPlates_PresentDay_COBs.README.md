# `Global_EarthByte_GPlates_PresentDay_COBs.gpmlz` — provenance and attribution

The present-day global continent-ocean boundary (COB) dataset of Müller et al. (2016), made
compatible with the Zahirovic et al. (2022) plate model: 695 passive-margin line features
(`gpml:PassiveContinentalBoundary`), on a Gee and Kent (2007) timescale. It traces passive
margins only, not active margins.

It is the default distance-to-passive-margin target of GPlately's paleobathymetry workflow:
`gplately.generate_passive_margin_distance_grids()`, `gplately.generate_paleobathymetry_grids()`, and the
`generate-distance-grids` and `paleobathymetry` CLI commands use it when no proximity
features are given. It suits most EarthByte Mesozoic–Cenozoic plate models published up to
2022, but not those with substantially altered COB outlines (the Clennett and Alfonso
families), and it does not capture passive margins from before Pangea's breakup (beyond
about 250 Ma). For those, give COB line segments that match the plate model, or contour the
continents to find passive margins through time: the `continent_polygon_features` of
`gplately.generate_paleobathymetry_grids()` and `gplately.generate_passive_margin_distance_grids()`
(`gplately paleobathymetry --contour-continents`), or
`gplately.generate_passive_margins()` (`gplately generate-passive-margins`) to pass its passive
margins in.

## Source

EarthByte's [simple_paleobathymetry](https://github.com/EarthByte/simple_paleobathymetry)
workflow, which GPlately's paleobathymetry support was ported from:
`data/Global_EarthByte_GPlates_PresentDay_COBs.gpmlz`, added in commit `12c9255`. This copy is
byte-identical to it (SHA-256 `cbb737a6cd78b0e0…`). None of the plate models available
through the Plate Model Manager provide this file: their `COBs` layers are continental
polygons, or (for Müller et al. 2019) a different line-segment dataset that includes
isochrons.

## Citation

Please cite the following when using this dataset:

> Müller, R.D., M. Seton, S. Zahirovic, S.E. Williams, K.J. Matthews, N.M. Wright,
> G.E. Shephard, K.T. Maloney, N. Barnett-Moore, M. Hosseinpour, D.J. Bower & J. Cannon
> (2016). Ocean basin evolution and global-scale plate reorganization events since Pangea
> breakup. *Annual Review of Earth and Planetary Sciences*, 44, 107–138,
> doi:10.1146/annurev-earth-060115-012211.

## Licence

Data by the EarthByte Group is licensed under a
[Creative Commons Attribution 3.0 Unported License](https://creativecommons.org/licenses/by/3.0/),
as stated on the [GPlates 2.5 data sets page](https://www.earthbyte.org/gplates-2-5-software-and-data-sets/).
