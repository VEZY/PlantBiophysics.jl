# Low wind, shortwave and aPPFD near the transition between heating and cooling.
# Reference temperatures were obtained
# by bisecting the thermal residual with Cₛ equilibrated at each fixed Tₗ.
function low_wind_cases()
    fvcb = Fvcb(α=0.24, VcMaxRef=60.0, JMaxRef=105.0)
    jb = JohnsonBerry(base=Fvcb(α=0.24, VcMaxRef=85.0, JMaxRef=140.0), gm=0.3)
    medlyn = Medlyn(0.03, 9.0)
    tuzet = CuticularConductance(Tuzet(0.03, 12.0, -1.5, 2.0, 30.0); gcw=0.004)
    energy = Monteith(ΔT=1e-4)
    return (
        (fvcb, medlyn, 0.12, 225.0, 27.0762804943, energy),
        (jb, tuzet, 0.075, 235.0, 27.0572864234, energy),
        (jb, tuzet, 0.12, 205.0, 27.0722838079, energy),
        # A single halving does not stabilize this case.
        (fvcb, medlyn, 0.10, 220.0, 27.0166425461, Monteith(ΔT=1e-4, maxiter=100)),
    )
end

function low_wind_leaf(energy, photo, law, width, photons)
    weather = Atmosphere(T=27.0, Rh=0.70, P=101.3, Cₐ=420.0, Wind=0.3, duration=Hour(1))
    inputs = Status(aPPFD=photons, Ra_SW_f=photons * (94.72289385 / 306.724758),
        sky_fraction=0.435274, d=width, Ψₗ=-1.0)
    leaf = Object(1; scale=:Leaf, status=inputs)
    on = Many(scale=:Leaf)
    scene = CompositeModel(leaf; environment=weather, applications=(
        ModelSpec(energy; name=:energy, on),
        ModelSpec(photo; name=:photosynthesis, on),
        ModelSpec(law; name=:stomatal_conductance, on),
    ))
    return scene, weather
end

function check_low_wind(s, energy, weather, root)
    @test 0 <= s.iter < energy.maxiter
    # The stopping rule uses the full correction, even after damping.
    capacity = weather.ρ * PlantMeteo.Constants().Cₚ * energy.aₛₕ * s.Gbₕ
    next_temperature = weather.T + (s.Rn - s.λE) / capacity
    @test abs(next_temperature - s.Tₗ) <= energy.ΔT
    @test abs(s.Tₗ - root) <= energy.ΔT
end
