module PlantBiophysics

import PlantSimEngine
import PlantSimEngine: @process, AbstractModel, TimeStepTable
import PlantSimEngine: Status

import PlantMeteo
import PlantMeteo: Weather, AbstractAtmosphere

import CSV
import Dates

import DataFrames.DataFrame # For convenience transformations
import DataFrames: Not, rename!, select!, select, dropmissing!, sort!, transform!
import DataFrames.names

import Base.show
import Base.getindex
import Base.length
import Base.iterate
import Base.keys
import LinearAlgebra
import LsqFit
using RecipesBase
import Statistics

# Keep empirical constants in single precision for Float32 leaf calculations.
# Other number types retain their usual promotion rules.
_literal(_, x) = x
_literal(::Float32, x) = Float32(x)

# Generic process methods
include("processes/light/light_interception.jl")
include("processes/light/radiation_basis.jl")
include("processes/photosynthesis/photosynthesis.jl")
include("processes/conductances/stomatal/stomatal_conductance.jl")
include("processes/energy/energy_balance.jl")

# Conversions
include("conversions.jl")

# γ_star
include("processes/gamma_star.jl")

# Light interception
include("processes/light/Beer.jl")
include("processes/light/Beer_shortwave.jl")
include("processes/light/constant_absorption.jl")

# Photosynthesis related files:
include("processes/photosynthesis/constantA.jl")
include("processes/photosynthesis/constantAGs.jl")
include("processes/photosynthesis/FvCB.jl")
include("processes/photosynthesis/FvCBIter.jl")
include("processes/photosynthesis/FvCBRaw.jl")
include("processes/photosynthesis/C4.jl")
include("processes/photosynthesis/CAM.jl")
include("processes/photosynthesis/temperature-dependence.jl")
include("processes/photosynthesis/FvCBTransport.jl")

# Stomatal conductance related files:
include("processes/conductances/stomatal/constantGs.jl")
include("processes/conductances/stomatal/medlyn.jl")
include("processes/conductances/stomatal/tuzet.jl")
include("processes/conductances/stomatal/cuticular.jl")
include("processes/conductances/stomatal/dynamics.jl")
include("processes/conductances/stomatal/buckley.jl")

# Boundary layer conductance:
include("processes/conductances/boundary/gb.jl")

# Energy balance
include("processes/energy/longwave_energy.jl")
# include("processes/energy/Missing.jl")
include("processes/energy/Monteith.jl")
include("processes/energy/SurfaceEnergy.jl")
include("processes/energy/RainInterception.jl")
include("processes/energy/SteadyLeafEnergy.jl")

# Whole-plant water balance and organ maintenance respiration
include("processes/hydraulics/steady_hydraulics.jl")
include("processes/respiration/Q10MaintenanceRespiration.jl")

# File IO
include("io/read_file.jl")
include("io/read_walz.jl")
include("io/read_licor6400.jl")
include("io/read_licor6800.jl")
include("io/read_ciras4.jl")
include("io/read_ess_dive.jl")

# Parameters optimization
include("fitting/fit_FvCB.jl")
include("fitting/fit_transport.jl")
include("fitting/fit_Medlyn.jl")
include("fitting/fit_Beer.jl")

# File IO
export read_walz, read_licor6400, read_licor6800, read_ess_dive, read_ciras4

# Conversions
export ms_to_mol
export mol_to_ms
export gbh_to_gbw
export gbw_to_gbh
export gsw_to_gsc
export gsc_to_gsw

# Light interception
export AbstractLight_InterceptionModel
export AbstractRadiation_Basis_ConversionModel
export Beer, BeerShortwave  # structs to hold the values for the Beer-Lambert law of light extinction
export ConstantAbsorption
export GroundToMeanLeafPPFD, GroundToMeanLeafShortwave

# Energy balance
export AbstractEnergy_BalanceModel
export SurfaceEnergy, SteadyLeafEnergy
export AbstractRain_InterceptionModel, RainInterception
export black_body
export grey_body
export net_longwave_radiation
export Monteith       # a struct to hold the values for the model of Monteith and Unsworth (2013)
export latent_heat, sensible_heat

# Photosynthesis
export AbstractPhotosynthesisModel
export ConstantA, ConstantAGs
export Fvcb # Parameters for the coupled Farquhar et al. (1980) model
export FvcbIter # To update...
export FvcbRaw # Parameters for the original Farquhar et al. (1980) model
export C4Raw, C4
export AbstractCam_Carbon_BalanceModel, CAMCarbonBalance
export FvcbMarquez, FvcbRectangularMarquez, JohnsonBerry, JohnsonBerryThermal, CuticularConductance

# Conductances
export AbstractStomatal_ConductanceModel
export gbₕ_free
export gbₕ_forced
export Medlyn, Tuzet, ConstantGs
export AbstractStomatal_DynamicsModel, StomatalDynamics
export Buckley

# Hydraulics and respiration
export AbstractPlant_HydraulicsModel, AbstractLeaf_HydraulicsModel
export SteadyPlantHydraulics, HydraulicLeafEnergy
export AbstractMaintenance_RespirationModel, Q10MaintenanceRespiration

# Model helpers
export get_km, Γ_star, arrhenius, get_J, gs_closure, gs_coupling, get_Cᵢⱼ, get_Cᵢᵥ, get_Dₕ
export Fvcb_net_assimilation, Fvcb_net_assimiliation

end
