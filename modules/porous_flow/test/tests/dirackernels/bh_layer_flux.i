# PorousFlowPointFluxBySubdomain: the flux of a borehole crossing two
# layers, summed per layer.
#
# The borehole, mesh and fluxes are those of bh_unit_weight.i, with the mesh split at z = 0 into
# the subdomains upper and lower.  The expected fluxes are (see bh_unit_weight.i)
#   flux = (1.3E-7, 2.4E-7, 2.2E-7, 1.0E-7) kg/s at z = (1.5, 0.5, -0.5, -1.5)
# so the upper layer gives 3.7E-7 kg/s and the lower 3.2E-7 kg/s, together the 6.9E-7 kg/s of the
# whole borehole (bh_report, the mass leaving in the time step of 1 s)
[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    nx = 1
    ny = 1
    nz = 4
    xmin = -0.5
    xmax = 0.5
    ymin = -0.5
    ymax = 0.5
    zmin = -2
    zmax = 2
  []
  [upper]
    type = SubdomainBoundingBoxGenerator
    input = gen
    bottom_left = '-1 -1 0'
    top_right = '1 1 2'
    block_id = 1
    block_name = upper
  []
  [lower]
    type = SubdomainBoundingBoxGenerator
    input = upper
    bottom_left = '-1 -1 -2'
    top_right = '1 1 0'
    block_id = 2
    block_name = lower
  []
[]

[GlobalParams]
  PorousFlowDictator = dictator
[]

[Variables]
  [pp]
    initial_condition = 1E7
  []
[]

[Kernels]
  [mass0]
    type = PorousFlowMassTimeDerivative
    fluid_component = 0
    variable = pp
  []
[]

[UserObjects]
  [borehole_total_outflow_mass]
    type = PorousFlowSumQuantity
  []
  [borehole_point_fluxes]
    type = PorousFlowPointFluxQuantity
  []
  [dictator]
    type = PorousFlowDictator
    porous_flow_vars = 'pp'
    number_fluid_phases = 1
    number_fluid_components = 1
  []
  [pc]
    type = PorousFlowCapillaryPressureVG
    m = 0.5
    alpha = 1e-7
  []
[]

[FluidProperties]
  [simple_fluid]
    type = SimpleFluidProperties
    bulk_modulus = 2e9
    viscosity = 1e-3
    density0 = 1000
    thermal_expansion = 0
  []
[]

[Materials]
  [temperature]
    type = PorousFlowTemperature
  []
  [ppss]
    type = PorousFlow1PhaseP
    porepressure = pp
    capillary_pressure = pc
  []
  [massfrac]
    type = PorousFlowMassFraction
  []
  [simple_fluid]
    type = PorousFlowSingleComponentFluid
    fp = simple_fluid
    phase = 0
  []
  [porosity]
    type = PorousFlowPorosityConst
    porosity = 0.1
  []
  [permeability]
    type = PorousFlowPermeabilityConst
    permeability = '1E-12 0 0 0 1E-12 0 0 0 1E-12'
  []
  [relperm]
    type = PorousFlowRelativePermeabilityCorey
    n = 2
    phase = 0
  []
[]

[DiracKernels]
  [bh]
    type = PorousFlowPeacemanBorehole
    variable = pp
    SumQuantityUO = borehole_total_outflow_mass
    PointFluxUO = borehole_point_fluxes
    point_file = bh_vertical.bh
    function_of = pressure
    fluid_phase = 0
    bottom_p_or_t = 9.9E6
    unit_weight = '0 0 -1E4'
    well_constant = 1E-12
    use_mobility = false
    character = 1
  []
[]

[Reporters]
  # One column per layer in the CSV output: layer_flux/upper and layer_flux/lower
  [layer_flux]
    type = PorousFlowPointFluxBySubdomain
    uo = borehole_point_fluxes
  []
[]

[Postprocessors]
  # Mass that left the porespace through the borehole in the time step (dt = 1 s)
  [bh_report]
    type = PorousFlowPlotQuantity
    uo = borehole_total_outflow_mass
  []
[]

[Executioner]
  type = Transient
  end_time = 1
  dt = 1
  solve_type = NEWTON
  nl_abs_tol = 1E-10
  nl_rel_tol = 1E-10
  nl_max_its = 10000
[]

[Preconditioning]
  [usual]
    type = SMP
    full = true
    petsc_options = '-snes_converged_reason'
    petsc_options_iname = '-ksp_type -pc_type -ksp_max_it'
    petsc_options_value = 'bcgs bjacobi 30'
  []
[]

[Outputs]
  file_base = bh_layer_flux
  exodus = false
  csv = true
  execute_on = timestep_end
[]
