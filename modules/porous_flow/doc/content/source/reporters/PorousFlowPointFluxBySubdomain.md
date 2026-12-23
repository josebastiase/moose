# PorousFlowPointFluxBySubdomain

This reports the flux recorded by a
[`PorousFlowPointFluxQuantity`](PorousFlowPointFluxQuantity.md) UserObject summed over the points
of a line sink, such as a [`PorousFlowPeacemanBorehole`](PorousFlowPeacemanBorehole.md), in each
subdomain of the mesh, or in each of the subdomains given by `block`.

The main use is a well that crosses several layers, each a subdomain of the mesh: one
`PorousFlowPointFluxBySubdomain` per well reports how much of the well's flow comes from (or goes
to) each layer.  Each sum is a Reporter value named after its subdomain, so the CSV output has a
column `<this object>/<subdomain>` per subdomain, as a time series.  This works whether the
borehole's bottom-hole pressure is prescribed or solved for to deliver a rate, and for
finite-element and finite-volume variables.

Like the recorded flux, each sum is an instantaneous rate (kg.s$^{-1}$ for fluid,
J.s$^{-1}$ for heat), positive where fluid leaves the porespace.  A point outside every reported
subdomain (or outside the mesh) is not counted.

!listing modules/porous_flow/test/tests/dirackernels/bh_layer_flux.i block=UserObjects Reporters

!syntax parameters /Reporters/PorousFlowPointFluxBySubdomain

!syntax inputs /Reporters/PorousFlowPointFluxBySubdomain

!syntax children /Reporters/PorousFlowPointFluxBySubdomain
