using FlexUnits, .UnitRegistry
import FlexUnits: DEFAULT_RATIONAL, FixedRational, map_dimensions, dimval, FixRat64, dB, Np, NoDims, ⊕, ⊖
import FlexUnits: assert_dimensionless, assert_dimension

using Test
using BenchmarkTools
using Aqua
using LinearAlgebra
using Statistics
using StaticArrays
using Dates

import Random
import Unitful

const DEFAULT_UNIT_TYPE = typeof(first(values(UnitRegistry.UNITS)))
const DEFAULT_DIM_TYPE  = FlexUnits.dimtype(DEFAULT_UNIT_TYPE)
const AT = AffineTransform{Float64}


@testset "Basic utilities" begin
    using FlexUnits

    #Basic Type operations
    @test UnitRegistry.utype() === DEFAULT_UNIT_TYPE
    @test UnitRegistry.dtype() === DEFAULT_DIM_TYPE

    d = Dimensions(m=2, kg=1, s=-2)
    D = typeof(d)
    @test d.m == 2
    @test d.kg == 1
    @test d.s == -2
    @test FlexUnits.dimtype(typeof(d)) == DEFAULT_DIM_TYPE
    @test FlexUnits.dimvaltype(typeof(u"m/s")) == DEFAULT_DIM_TYPE
    @test uscale(d) == 1
    @test uoffset(d) == 0
    @test FlexUnits.usymbol(d) == FlexUnits.DEFAULT_USYMBOL
    @test eltype(D) == FixRat32
    @test FlexUnits.dimpowtype(D) == FixRat32
    @test FlexUnits.dimpowtype(typeof(ud"m/s")) == FixRat32
    @test FlexUnits.is_dimension(u"m/s")
    @test FlexUnits.is_dimension(dimension(u"m/s"))
    @test FlexUnits.is_dimension(ud"m/s")
    @test !FlexUnits.is_dimension(u"kPa")
    @test FlexUnits.is_scalar(u"m/s")
    @test FlexUnits.is_scalar(dimension(u"m/s"))
    @test FlexUnits.is_scalar(ud"m/s")
    @test !FlexUnits.is_scalar(u"°F")
    @test udynamic(u"m/s") === ud"m/s"
    @test udynamic(dimension(u"m/s")) === dimension(ud"m/s")

    @test U"kg" == typeof(u"kg")
    @test D"kg" == StaticDims{DEFAULT_DIM_TYPE(kg=1)}

    @test FlexUnits.remove_offset(u"°C") == u"K"
    @test FlexUnits.constructorof(typeof(Dimensions())) == Dimensions
    @test FlexUnits.constructorof(typeof(u"m")) == Units
    @test FlexUnits.constructorof(typeof(1.0*u"m")) == Quantity
    @test FlexUnits.constructorof(typeof((1.0+im)*u"m")) == Quantity
    @test FlexUnits.constructorof(typeof(quantity("this", ud"m"))) == FlexQuant
    @test FlexUnits.constructorof(Array{Float64}) == Array

    t_none = NoTransform()
    @test t_none(1) === 1
    @test t_none(AffineTransform()) === AffineTransform()
    @test uscale(t_none) == 1
    @test uoffset(t_none) == 0
    @test FlexUnits.is_identity(t_none)
    @test FlexUnits.is_scalar(t_none)

    @test StaticDims(dimension(ud"m/s")) == StaticDims{dimension(ud"m/s")}()
    @test_throws ArgumentError StaticDims{dimension(ud"m/s")}(dimension(ud"kg/s"))

    t_affine = AffineTransform()
    t_affine2 = AffineTransform(scale=2.0, offset=1.0)
    @test t_affine((1,2,3)) == (1.0, 2.0, 3.0)
    @test t_affine2((1,2,3)) == (3.0, 5.0, 7.0)
    @test t_affine(t_affine2) == t_affine2
    @test t_affine2(t_none) == t_affine2
    @test uscale(t_affine2) == 2
    @test uoffset(t_affine2) == 1

    @test Units{Dimensions{FixRat32}}(Dimensions{FixRat64}(m=1), AffineTransform()) == ud"m"
    @test Units(ud"m/s") === ud"m/s"
    @test Units(u"m/s") === u"m/s"
    @test FlexUnits.dimtype(Units{Dimensions{FixRat32}}(Dimensions{FixRat64}(m=1), AffineTransform())) <: Dimensions{FixRat32}
    @test FlexUnits.dimtype(Units(Dimensions{FixRat64}(m=1), AffineTransform())) <: Dimensions{FixRat64}
    @test FlexUnits.dimtype(u"m/s") == typeof(dimension(u"m/s"))
    @test ustatic(Units(dimension(ud"m/s"), AffineTransform(), Symbol("m/s"))) === u"m/s"

    @test ustrip(Quantity{Float32}(1.0, u"m/s")) === Float32(1)
    @test FlexUnits.unittype(Quantity{Float64, typeof(u"m/s")}) == typeof(u"m/s")
    @test FlexUnits.dimvaltype(Quantity{Float64, typeof(u"m/s")}) == Dimensions{FixRat32}
    @test FlexUnits.dimvaltype(1.0u"kJ") == Dimensions{FixRat32}
    @test FlexUnits.dimtype(1.0u"m") == StaticDims{Dimensions(m=1)}
    @test udynamic(1.0u"kJ") === ubase(1.0ud"kJ")
    @test assert_dimension(dimension(u"m/s")) == dimension(u"m/s")

    #Basic utility functions
    vsum = sum(ones(5,3).*[u"rpm" u"kg/hr" u"kPa"], dims=1)

    FlexUnits.pretty_print_units(false)
    @test string(1.0u"kg*m^2/s^2") == "(1.0)(m^2*kg)/s^2"
    @test string(1.0u"1/s^2") == "(1.0)1/s^2"
    @test string(1.0*(ud"km/hr"*ud"m/s")) == "(0.2777777777777778)m^2/s^2"
    #@test string(u"m/s"*u"m/s") == "Units{StaticDims{m^2/s^2}, AffineTransform{Float64}}(m^2/s^2, AffineTransform{Float64}(1.0, 0.0), :_)"
    @test string(zero(typeof(1ud"m/s"))) == "(0.0)?/?"
    #@test string(vsum) == "Quantity{Float64, Dimensions{FixRat32}}[(0.5235987755982988)1/s (0.001388888888888889)kg/s (5000.0)kg/(m*s^2)]"

    FlexUnits.pretty_print_units(true)
    @test string(1.0u"kg*m^2/s^2")  == "1.0 (m² kg)/s²"
    @test string(1.0u"1/s^2")  == "1.0 1/s²"
    @test string(1.0*(ud"km/hr"*ud"m/s")) == "0.2777777777777778 m²/s²"
    #@test string(u"m/s"*u"m/s") == "Units{StaticDims{m²/s²}, AffineTransform{Float64}}(m²/s², AffineTransform{Float64}(1.0, 0.0), :_)"
    @test string(zero(typeof(1ud"m/s"))) == "0.0 ?/?"
    #@test string(vsum) == "Quantity{Float64, Dimensions{FixRat32}}[0.5235987755982988 1/s 0.001388888888888889 kg/s 5000.0 kg/(m s²)]"


    #Vector operations
    vq = quantity([1,2], u"m/s")
    @test [1,2].*u"m/s" == [1u"m/s", 2u"m/s"]
    @test [1,2].*(5u"m/s") == [5.0u"m/s", 10.0u"m/s"]
    @test vq[:] == quantity([1,2], u"m/s")
    @test vq[1] == 1*u"m/s"
    @test vq[CartesianIndex(1)] == 1*u"m/s"
    @test all([q for q in vq] .== vq)
    @test vq[begin] == 1*u"m/s"
    @test vq[end] == 2*u"m/s"

    #Size indicators for quantities
    tx = [1, 3.6, 501.3]
    tq = tx.*u"kg/hr"
    @test size(tq) == size(tx)
    @test length(tq) == length(tx)
    @test axes(tq) == axes(tx)
    @test ndims(tq) == ndims(tx)
    @test ndims(typeof(tq)) == ndims(typeof(tx))
    @test Base.broadcastable(tq) == tq

    #Size indicators for units
    @test size(u"kW") == size(1)
    @test length(u"kW") == length(1)
    @test axes(u"kW") == axes(1)
    @test ndims(u"kW") == ndims(1)
    @test ndims(typeof(u"kW")) == ndims(Float64)
    @test iterate(u"kW") == (u"kW", nothing)
    @test (5u"kg/hr")[] == 5u"kg/hr"

    #Degrees 
    @test sind(30u"°") ≈ 0.5
    @test cosd(60u"°") ≈ 0.5 
    @test tand(45u"°") ≈ 1.0

end

@testset "Math on various types" begin
    FlexUnits.PRETTY_DIM_OUTPUT[] = true

    for Q in [Quantity], T in [Float16, Float32, Float64], R in [DEFAULT_RATIONAL, Rational{Int16}, Rational{Int32}]

        D = Dimensions{R}
        x = Q(T(0.2), D(m=1, kg=2.5, s=-1))

        @test typeof(x).parameters[1] == T
        @test typeof(x).parameters[2] == D
        @test ustrip(x) ≈ T(0.2)
        @test dimension(x) == D(m=1, kg=5//2, s=-1)
        if R == DEFAULT_RATIONAL
            @test dimension(x) == Dimensions(m=1, kg=5//2, s=-1)
        end

        y = x^2

        @test typeof(y) <: Quantity
        @test typeof(x).parameters[1] == T
        @test typeof(x).parameters[2] == D
        @test ustrip(y) ≈ T(0.04)

        FlexUnits.pretty_print_units(true)
        if R <: Rational
            @test string(x) == "0.2 (m kg⁵ᐟ²)/s"
            @test string(inv(x)) == "5.0 s/(m kg⁵ᐟ²)"
        end

        y = x - x
        @test iszero(x) == false
        @test iszero(y) == true
        @test iszero(dimension(y)) == false

        y = -x
        @test ustrip(y) == -ustrip(x)
        @test dimension(y) == dimension(x)

        y = x / x
        @test iszero(dimension(x)) == false
        @test iszero(dimension(y)) == true

        y = x * Inf32
        @test typeof(y).parameters[1] == promote_type(T, Float32)
        @test typeof(y).parameters[2] == D
        @test isfinite(x)
        @test !isfinite(y)

        u = Dimensions{R}(m=2//5)
        x = Quantity(-1.2, u)

        @test typemax(x) == Quantity(typemax(-1.2), u)

        @test abs(x) == Quantity(1.2, u)
        @test abs(x) == abs(Quantity(1.2, u))
        @test abs2(x) == Quantity(abs2(-1.2), u^2)

        @test deepcopy(x) == x

        @test iszero(x) == false
        @test iszero(x * 0) == true
        @test isfinite(x) == true
        @test isfinite(x * Inf) == false
        @test isfinite(x * NaN) == false
        @test isinf(x * Inf) == true
        @test isnan(x) == false
        @test isnan(x * NaN) == true
        @test isreal(x) == true
        @test isreal(x * (1 + 2im)) == false
        @test signbit(x) == true
        @test signbit(-x) == false
        @test isempty(x) == false
        @test isempty(quantity([0.0, 1.0], u)) == false
        @test isempty(quantity(Float64[], u)) == true
        @test zero(Dimensions{R}) === Dimensions{R}()

        #Static identity transform tests
        @test zero(1u"m/s") + 2.0u"m/s" == 2.0u"m/s"
        @test zero(typeof(1u"m/s")) + 2.0u"m/s" == 2.0u"m/s"
        @test zero(typeof(ubase(1u"m/s"))) + 2.0u"m/s" == ubase(2.0u"m/s")
        @test zero(zero(typeof(ubase(1u"m/s")))) + 2.0u"m/s" == ubase(2.0u"m/s")
        @test zero(typeof(zero(typeof(ubase(1u"m/s"))))) + 2.0u"m/s" == ubase(2.0u"m/s")
        @test max(typemin(1.0u"m/s"), 0.0u"m/s") == 0.0u"m/s"
        @test max(typemin(typeof(1.0u"m/s")), 0.0u"m/s") == 0.0u"m/s"
        @test min(typemax(-1.0u"m/s"), 0.0u"m/s") == 0.0u"m/s"
        @test min(typemax(typeof(1.0u"m/s")), 0.0u"m/s") == 0.0u"m/s"

        @test one(Quantity{T, Units{Dimensions{R}, AT}}) === one(T)
        @test oneunit(typeof(5.0u"m/s")) == 1.0u"m/s"
        @test_throws ArgumentError oneunit(Quantity{T, Units{Dimensions{R}, AT}})

        @test min(0.0u"kg/hr", 1.2u"lb/s") == 0u"kg/s"
        @test max(0.0u"kg/hr", 1.2u"lb/s") == 1.2u"lb/s"
        @test max(0.0u"°C", 0.0u"°F") == ubase(0.0u"°C")
        @test maximum([1.0u"lb/hr", 1.0u"kg/hr", 1.0u"kg/s"]) == 1.0u"kg/s"
        @test minimum([1.0u"lb/hr", 1.0u"kg/hr", 1.0u"kg/s"]) == 1.0u"lb/hr"
        @test sort([1.0u"kg/s", 1.0u"lb/hr", 1.0u"kg/hr"]) == [1.0u"lb/hr", 1.0u"kg/hr", 1.0u"kg/s"]

        #Dynamic identity transform tests
        @test zero(1ud"m/s") + 2.0ud"m/s" == 2.0ud"m/s"
        @test zero(typeof(1ud"m/s")) + 2.0ud"m/s" == 2.0ud"m/s"
        @test zero(typeof(ubase(1ud"m/s"))) + 2.0ud"m/s" == ubase(2.0ud"m/s")
        @test zero(zero(typeof(ubase(1ud"m/s")))) + 2.0ud"m/s" == ubase(2.0ud"m/s")
        @test zero(typeof(zero(typeof(ubase(1ud"m/s"))))) + 2.0ud"m/s" == ubase(2.0ud"m/s")
        @test max(typemin(1.0ud"m/s"), 0.0ud"m/s") == 0.0ud"m/s"
        @test max(typemin(typeof(1.0ud"m/s")), 0.0ud"m/s") == 0.0ud"m/s"
        @test min(typemax(-1.0ud"m/s"), 0.0ud"m/s") == 0.0ud"m/s"
        @test min(typemax(typeof(1.0ud"m/s")), 0.0ud"m/s") == 0.0ud"m/s"

        @test one(Quantity{T, Units{Dimensions{R}, AT}}) === one(T)
        @test_throws ArgumentError oneunit(Quantity{T, Units{Dimensions{R}, AT}})
        @test oneunit(Quantity{T, Dimensions{R}}) === Quantity(one(T), FlexUnits.unknown(Dimensions{R}))

        @test min(0.0ud"kg/hr", 1.2ud"lb/s") == 0ud"kg/s"
        @test max(0.0ud"kg/hr", 1.2ud"lb/s") == 1.2ud"lb/s"
        @test max(0.0ud"°C", 0.0ud"°F") == ubase(0.0ud"°C")
        @test maximum([1.0ud"lb/hr", 1.0ud"kg/hr", 1.0ud"kg/s"]) == 1.0ud"kg/s"
        @test minimum([1.0ud"lb/hr", 1.0ud"kg/hr", 1.0ud"kg/s"]) == 1.0ud"lb/hr"
        @test sort([1.0ud"kg/s", 1.0ud"lb/hr", 1.0ud"kg/hr"]) == [1.0ud"lb/hr", 1.0ud"kg/hr", 1.0ud"kg/s"]

        #Cannot check iszero on non-affine units
        @test_throws NotScalarError iszero(5u"K" |> u"°C")
        @test_throws NotScalarError iszero(5ud"K" |> ud"°C")

        #Check for irrational special case 
        @test Quantity{T,U"°"}(180, u"°") == pi #Irrational has special equality method for number
        @test FlexQuant{T,U"°"}(180, u"°") ≈ pi #FlexQuant isn't a number so we have to test approximation
    end

    #Other mathematical operators/functions
    +(5u"m") == 5u"m"
    @test sin(5u"rad") ≈ sin(5)
    @test cos(60u"deg") ≈ 0.5
    @test tan(45u"°") ≈ 1
    @test 5u"km/hr" < 6u"km/hr"
    @test 5u"m/s" > 5u"km/hr"
    @test 5u"km/hr" <= 6u"km/hr"
    @test 5u"m/s" >= 5u"km/hr"
    @test 5u"m/s" >= 5u"m/s"
    @test 5u"m/s" <= 5u"m/s"
    @test_throws DimensionError 5u"m/s" <= 5u"kg"

    t = 0.0u"s"; dt = 0.01u"s"; c = 0.161; f=100.0u"Hz"
    @test muladd(c, dt, t) == 0.00161u"s"
    @test muladd(dt, c, t) == 0.00161u"s"
    @test muladd(c*u"", dt, t) == 0.00161u"s"
    @test muladd(t, f, c) == 0.161

    @test flipsign(dt, f) == dt
    @test flipsign(dt, -f) == -dt
    @test flipsign(dt, c) == dt
    @test flipsign(dt, -c) == -dt
    @test t*dt*f == 0*u"s"

    @test ustrip(round(u"MPa", 30000u"psi")) == 207
    @test round(Int32, u"MPa", 30000u"psi") isa Quantity{Int32}
    @test ustrip(round(u"MPa", 30000u"psi", RoundUp)) == 207
    @test ustrip(round(u"MPa", 30000u"psi", RoundDown)) == 206
    @test ustrip(round(u"MPa", 30000u"psi", RoundNearest, digits=2)) == 206.84
    @test ustrip(round(u"MPa", 30000u"psi", digits=2)) == 206.84
    @test ustrip(ceil(u"MPa", 30000u"psi")) == 207
    @test ustrip(floor(u"MPa", 30000u"psi")) == 206
    @test ustrip(trunc(u"MPa", 30000u"psi")) == 206
    @test ustrip(trunc(u"MPa", 30000u"psi", digits=2)) == 206.84

    @test ustrip(round(u"%", 0.234)) == 23
    @test round(Int32, u"%", 0.234) isa Quantity{Int32}
    @test ustrip(round(u"%", 0.234, RoundUp)) == 24
    @test ustrip(round(u"%", 0.234, RoundDown)) == 23
    @test ustrip(round(u"%", 0.234, RoundNearest, digits=2)) == 23.4
    @test ustrip(ceil(u"%", 0.234)) == 24
    @test ustrip(floor(u"%", 0.234)) == 23
    @test ustrip(trunc(u"%", 0.234)) == 23

    #Math on arrays of number quantities
    mq = [5*u"m/s" 2u"m/s^2"; 1*u"kg/s" 4*u"kg/s^2"]
    vq = [1u"s", 2u"s^2"]
    @test mq*vq == [9.0u"m", 9.0u"kg"]
    @test mq + 2*mq == 3*mq
    @test 3.0.*mq .- 2.0.*mq == mq
    @test vq.*vq == [1u"s^2", 4u"s^4"]

    #Math on arrays of quantities
    q0 = [1 2; 3 4]
    qm = q0 .* u"m/s"
    @test sum(qm) ≈ 10u"m/s"
    @test qm[1] == 1u"m/s"

    #Math on ranges
    @test 5u"m":9u"m" isa AbstractRange
    @test range(5u"m", 9u"m", 4) isa AbstractRange
    @test (5:9)*u"m" isa FlexQuant{<:AbstractRange}
    @test (5:9).*1u"m" isa AbstractRange
    @test (5:9).*u"m" isa AbstractVector
    @test (5:9).*dB(u"m") isa AbstractVector
    @test (0:10)*dB(u"m") isa FlexQuant{<:AbstractVector}
    @test range(2dB(u"m"), 5dB(u"m"), step=1dB(u"")) isa AbstractRange
    @test 2dB(u"m"):5dB(u"m") isa AbstractRange

    #Other math on unknown dimensions
    u_unk = FlexUnits.unknown(FlexUnits.dimtype(ud""))
    @test +(zero(typeof(1ud""))) == zero(typeof(1ud""))
    @test zero(typeof(1ud""))^2 == zero(typeof(1ud""))
    @test zero(typeof(1ud"")) + (1ud"m/s") == 1.0ud"m/s"
    @test (1ud"m/s") + zero(typeof(1ud"")) == 1.0ud"m/s"
    @test zero(typeof(1ud""))*(1ud"m/s") == 0.0u_unk
    @test (1ud"m/s")*zero(typeof(1ud"")) == 0.0u_unk
    @test zero(typeof(1ud""))*zero(typeof(1ud"")) == zero(typeof(1ud""))
    @test zero(typeof(1ud""))/(1ud"m/s") == 0.0u_unk
    @test (1ud"m/s")/zero(typeof(1ud"")) == Inf*u_unk
    @test unit(zero(typeof(1ud""))/zero(typeof(1ud""))) == unit(zero(typeof(1ud"")))
    @test zero(Quantity{Float64,Dimensions{FixRat32}}) == zero(typeof(1ud""))

    #Math on unit transforms
    @test AffineTransform(scale=2, offset=0)*2 == AffineTransform(scale=4, offset=0)
    @test AffineTransform(scale=2, offset=1)*2 == AffineTransform(scale=4, offset=0)
    @test AffineTransform(scale=2, offset=0)/2 == AffineTransform(scale=1, offset=0)
    @test NoTransform()^60 == NoTransform()
    @test AffineTransform()^60 == AffineTransform()
    @test AffineTransform(scale=2, offset=1)^2 == AffineTransform(scale=4, offset=0)
    @test NoTransform()/2 == AffineTransform(scale=0.5, offset=0)

    #Math on units
    @test ud"m/s"*ud"m/s" == ud"m^2/s^2"
    @test u"m/s"*u"m/s" == u"m^2/s^2"
    @test ud"m/s"/ud"kg/s" == ud"m/kg"
    @test u"m/s"/u"kg/s" == u"m/kg"
    @test (1.0ud"m/s")*u"m/s" == 1.0ud"m^2/s^2"
    @test ud"m/s"*(1.0ud"m/s") == 1.0ud"m^2/s^2"
    @test (1.0ud"m/s")/ud"kg/s" == 1.0ud"m/kg"
    @test ud"m/s"/(1.0ud"kg/s") == 1.0ud"m/kg"

    #Comparisons and math on missing
    @test 1.0u"" ≈ 1.0
    @test 1.0 ≈ 1.0u""
    @test ismissing(missing ≈ 1.0u"kg")
    @test ismissing(1.0u"kg" ≈ missing)
    @test ismissing(1u"m/s" + missing)
    @test ismissing(missing + 2u"kPa")
    @test ismissing(1u"m/s" - missing)
    @test ismissing(missing - 2u"kPa")
    @test ismissing(1u"m/s" * missing)
    @test ismissing(missing * 2u"kPa")
    @test ismissing(1u"m/s" / missing)
    @test ismissing(missing / 2u"kPa")
end

@testset "Dates" begin
    # Static dimension conversions
    @test quantity(D"s", Nanosecond(5)) == quantity(5, u"ns")
    @test quantity(D"s", Microsecond(5)) == quantity(5, u"μs")
    @test quantity(D"s", Millisecond(5)) == quantity(5, u"ms")
    @test quantity(D"s", Second(5)) == quantity(5, u"s")
    @test quantity(D"s", Minute(5)) == quantity(5, u"min")
    @test quantity(D"s", Hour(5)) == quantity(5, u"hr")
    @test quantity(D"s", Day(5)) == quantity(5, u"day")
    @test quantity(D"s", Week(5)) == quantity(5, u"wk")

    # Dynamic dimension conversions
    @test quantity(Dimensions{FixRat32}, Nanosecond(5)) == quantity(5, ud"ns")
    @test quantity(Dimensions{FixRat32}, Microsecond(5)) == quantity(5, ud"μs")
    @test quantity(Dimensions{FixRat32}, Millisecond(5)) == quantity(5, ud"ms")
    @test quantity(Dimensions{FixRat32}, Second(5)) == quantity(5, ud"s")
    @test quantity(Dimensions{FixRat32}, Minute(5)) == quantity(5, ud"min")
    @test quantity(Dimensions{FixRat32}, Hour(5)) == quantity(5, ud"hr")
    @test quantity(Dimensions{FixRat32}, Day(5)) == quantity(5, ud"day")
    @test quantity(Dimensions{FixRat32}, Week(5)) == quantity(5, ud"wk")

    # Ensure that there is no quantity function that works without specifying dimension type 
    @test_throws MethodError quantity(Nanosecond(5))

    # Ensure that a date time difference works 
    @test quantity(D"s", DateTime("2025-02-15T15:01:32") - DateTime("2025-01-30T12:19:17")) == 1392135000u"ms"
    @test quantity(D"s", Week(1) + Day(1) + Hour(1) + Second(1) + Millisecond(2)) == 694801002u"ms"

    # Test units 
    @test Units{D"s",AffineTransform{Float64}}(Nanosecond) == u"ns"
    @test Units{D"s",AffineTransform{Float64}}(Microsecond) == u"μs"
    @test Units{D"s",AffineTransform{Float64}}(Millisecond) == u"ms"
    @test Units{D"s",AffineTransform{Float64}}(Second) == u"s"
    @test Units{D"s",AffineTransform{Float64}}(Minute) == u"min"
    @test Units{D"s",AffineTransform{Float64}}(Hour) == u"hr"
    @test Units{D"s",AffineTransform{Float64}}(Day) == u"day"
    @test Units{D"s",AffineTransform{Float64}}(Week) == u"wk"

    # Test basic arithmetic
    @test Minute(1) + 1u"s" == 61u"s"
    @test 1u"s" + Minute(1) == 61u"s"
    @test Minute(1) - 1u"s" == 59u"s"
    @test 1u"min" - Second(1) == 59u"s"
    @test Minute(1) / 60u"s" == 1.0 
    @test 60u"s" / 1u"min" == 1.0
    @test Minute(1) * 1u"s" == 60u"s^2"
    @test 1u"s" * Minute(1) == 60u"s^2"
    @test Minute(1)*u"s" == 60u"s^2"
    @test Minute(1)/u"s" == 60.0

    # Test rounding
    @test round(Hour, 1.01u"hr") === Hour(1)
    @test floor(Hour, 1.01u"hr") === Hour(1)
    @test ceil(Hour, 1.01u"hr") === Hour(2)
    @test trunc(Hour, 1.01u"hr") === Hour(1)

    @test round(u"day", Hour(25)) == quantity(1, u"day")
    @test floor(u"day", Hour(25)) == quantity(1, u"day")
    @test ceil(u"day", Hour(25)) == quantity(2, u"day")
    @test trunc(u"day", Hour(25)) == quantity(1, u"day")
end

@testset "Dynamic unit functionality" begin
    x = Quantity(0.2, Dimensions(m=1, kg=2.5, s=-1))
    u = ustrip(x)

    #Test round-trip parsing
    @test ubase(x) ≈ ustrip(x)*uparse(FlexUnits.ustring(unit(x), pretty=false))

    #Test toggling pretty-print
    pretty_print_units(false)
    xp = ustrip(x)*uparse(string(unit(x)))
    pretty_print_units(true)
    @test ubase(xp) ≈ ubase(x)

    #Ustrip tests
    x = quantity(1.3, ud"km/s^2")
    @test ustrip(x) == 1.3
    @test dstrip(x) == 1300  # SI base units
    @test x == q"1.3km/s^2"
    @test typeof(x) == typeof(q"1.3km/s^2")
    @test abs(x) === ubase(q"1.3km/s^2")

    y = quantity(0.9, ud"sqrt(mΩ)")
    @test typeof(y) == Quantity{Float64, Units{Dimensions{DEFAULT_RATIONAL}, AT}}
    @test typeof(ubase(y)) == Quantity{Float64, Dimensions{DEFAULT_RATIONAL}}
    @test dstrip(y) ≈ 0.02846049894151541
    @test y ≈ q"(0.9*sqrt(mΩ))"

    y = quantity(BigFloat(0.3), ud"mΩ")
    @test typeof(y) == Quantity{BigFloat, Units{Dimensions{DEFAULT_RATIONAL}, AT}}
    @test dstrip(y) ≈ 0.0003

    y32 = convert(Quantity{Float32, Units{Dimensions{DEFAULT_RATIONAL}, AT}}, y)
    @test typeof(y32) == Quantity{Float32, Units{Dimensions{DEFAULT_RATIONAL}, AT}}

    z = quantity(1.0, ud"yr")
    @test dstrip(z) ≈ 60 * 60 * 24 * 365.25
    @test z === quantity(1.0, uparse("yr"))
    @test z === qparse("1yr")
    @test 1/z === ubase(qparse("1/yr"))
    @test ubase(z) === ubase(qparse("1*yr"))
    @test qparse("yr") == 1*ud"yr"

    # Test type stability of extreme range of units
    U = typeof(first(values(UnitRegistry.UNITS)))
    @test typeof(ud"s"^2) == U
    @test typeof(ud"Ω") == U

    @test_throws ArgumentError uparse(":x")
    @test_throws ArgumentError qparse(":x")
    @test_throws "Symbol x not found" uparse("x")
    @test_throws "Unexpected expression" uparse("import ..Units")
    @test_throws "Unexpected expression" uparse("(m, m)")
    @test_throws LoadError eval(:(us"x"))

    #Basic mathematical operations
    xp = 1ud"percent"
    xv = 1ud"m/s"

    @test +(xp, xp, xp) + 1 == 1.03
    @test xp + 1 == 1.01
    @test 1 + xp == 1.01
    @test xv + xv == 2ud"m/s"
    @test (xv + xv) isa Quantity{Float64, <:Dimensions}

    @test 1 - xp == 0.99
    @test xp - 1 == -0.99
    @test xv - xv == 0ud"m/s"
    @test (xv - xv) isa Quantity{Float64, <:Dimensions}

    @test_throws DimensionError xv + 1
    @test_throws DimensionError 1 + xv

    @test xv*1 == 1ud"m/s"
    @test xv*1 === 1ud"m/s"
    @test xv*1 === ubase(1ud"m/s")
    @test xp*1 == 0.01*ud""
    @test xv*xv == 1ud"m^2/s^2"
    @test *(xv,xv,xv) == 1ud"m^3/s^3"
    @test cbrt(*(xv,xv,xv)) == 1ud"m/s"
    @test ud"m/s" / unit(ubase(1ud"m/s")) == ud""
    @test cbrt(ud"m^3/s^3") == ud"m/s"
    @test abs2(dimension(ud"m/s")) == dimension(ud"m^2/s^2")

    @test xv/1 == 1ud"m/s"
    @test xp/1 == 0.01*ud""
    @test xv/xv == 1ud""

    @test sqrt(4*xv) == 2ud"m^0.5/s^0.5"
    @test (4*xv)^0.5 == 2ud"m^0.5/s^0.5"
    @test (2*xv)^2 == 4ud"m^2/s^2"

    @test (1.0ud"m")^0 == 1.0ud""
    @test (1.0ud"m")^1 == 1.0ud"m"
    @test (1.0ud"m")^2 == 1.0ud"m^2"
    @test (1.0ud"m")^3 == 1.0ud"m^3"
    @test (1.0ud"m")^4 == 1.0ud"m^4"
    @test (1.0ud"m")^(-1) == 1.0ud"1/m"
    @test (1.0ud"m")^(-2) == 1.0ud"m^(-2)"
    @test (1.0ud"m")^(-3) == 1.0ud"1/m^3"

    @test_throws "^ not defined" 2.0^(1ud"m/s")
    @test_throws "^ not defined" (1ud"m/s")^(1ud"m/s")

    @test_throws ArgumentError uparse("s[1]")
    @test_throws ArgumentError uparse("pounds_per_hour")


    #Tests on truly affine units
    °C  = ud"°C"
    °F  = ud"°F"
    K   = ud"K"
    @test dimension(°C).K == 1
    @test dimension(°C).m == 0
    @test °C == ud"degC"
    @test °F == ud"degF"
    @test 5°C - 4°C == 1K
    @test 5°C + 4°C == 282.15°C
    @test 5°C + 4°C - 0°C == 9°C
    @test qparse("0°C") == 0°C
    @test 0*uparse("°C") == 0°C

    #Ambiguity tests
    cplx  = 1.0 + im
    cplxb = Complex{Bool}(true + im)
    @test xv*cplx  === ubase(Quantity(cplx, ud"m/s"))
    @test xv*cplxb === ubase(Quantity(cplxb, ud"m/s"))
    @test cplx*xv  === ubase(Quantity(cplx, ud"m/s"))
    @test cplxb*xv === ubase(Quantity(cplxb, ud"m/s"))

    @test xv/cplx  === ubase(Quantity(inv(cplx), ud"m/s"))
    @test xv/cplxb === ubase(Quantity(inv(cplxb), ud"m/s"))
    @test cplx/xv  === ubase(Quantity(cplx, inv(ud"m/s")))
    @test cplxb/xv === ubase(Quantity(cplxb, inv(ud"m/s")))

    @test cplx + xp === cplx + 0.01
    @test xp + cplx === cplx + 0.01
    @test cplxb + xp === 0.01 + cplxb
    @test xp + cplxb === 0.01 + cplxb

    @test cplx - xp === cplx - 0.01
    @test xp - cplx === 0.01 - cplx
    @test cplxb - xp === cplxb - 0.01
    @test xp - cplxb === 0.01 - cplxb

    # Constructors
    kelvin = Units(dims=ud"K", tobase=AffineTransform())
    @test 1*kelvin == 1K

    rankine = Units(tobase=AffineTransform(scale=5/9, offset=0.0), dims=K)
    @test 1*rankine == (5/9)K

    fahrenheit = Units(tobase=AffineTransform(scale=5/9, offset=(273.15-32*5/9)), dims=K)
    @test 1*fahrenheit ≈ 1°F

    celsius = Units(tobase=AffineTransform(offset=273.15), dims=K)
    @test 1*celsius ≈ 1°C

    # Round-trip sanity checks
    @test -40°C ≈ -40°F
    @test -40.0*celsius ≈ -40.0*fahrenheit

    # Test promotion explicitly for coverage:
    @test eltype([1ud"km/hr", 1.0ud"km/hr"]) <: Quantity{Float64, Dimensions{FixRat32}}
    @test eltype([Units(dimval(u"m/s")), ud"m/s"]) <: Units{Dimensions{FixRat32}, AT}
    @test promote_type(Units{Dimensions{Int16}, AT}, Units{Dimensions{Int32}, AT}) === Units{Dimensions{Int32}, AT}
    @test promote_type(Dimensions{Int16}, Units{Dimensions{Int32}, AT}) === Units{Dimensions{Int32}, AT}

    # Test conversions
    @test 1°C |> K isa Quantity{<:Real, <:Units}
    @test 1°C |> unit(ubase(1K)) isa Quantity{<:Real, <:Dimensions}
    @test  °C |> unit(ubase(1K)) isa AffineTransform

    @test 0°C |> ud"K" == 273.15ud"K"
    @test 1ud"K" |> °C isa Quantity{<:Real, <:Units}
    @test 0ud"K" |> °C  == -273.15°C
    @test °C |> °F isa AffineTransform
    @test 0°C |> °F ≈ 32°F
    @test (°C |> °F)(0) ≈ 32

    @test Units(dims=ud"Pa", tobase=AffineTransform()) == ud"Pa"
    @test Units(dims=ud"kPa", tobase=AffineTransform(), symbol=:kPa) == ud"kPa"

    # Test display against errors
    celsius = Units(tobase=AffineTransform(offset=273.15), dims=ud"K")
    psi = Units(6.89476ud"kPa")
    io = IOBuffer()
    @test isnothing(show(io, (dimension(°F), dimension(ud"K"), psi, celsius, fahrenheit)))

    # Test updating affine units
    @test register_unit("°C" => °C) isa AbstractDict # Updating the same value does nothing for unit
    @test register_unit("K" => Dimensions(K=1)) isa AbstractDict # same value yields nothing for dimension
    @test_throws MethodError register_unit(ud"K") # cannot register only a unit

    # Cannot re-register a unit if its value changes nor can we delete a unit
    @test_throws RegistryTools.PermanentDictError register_unit("°C"=>ud"°F")
    @test_throws RegistryTools.PermanentDictError delete!(UnitRegistry.UNITS, :m)

    # Cannot register non-parsable unit
    @test_throws ArgumentError register_unit("m/s"=>ud"m/s")

    # Test map_dimensions
    @test map_dimensions(+, dimension(ud"m/s"), dimension(ud"m/s")) == Dimensions(m=2, s=-2)
    @test map_dimensions(-, dimension(ud"m"), dimension(ud"s"))     == Dimensions(m=1, s=-1)
    @test map_dimensions(Base.Fix1(*,2), dimension(ud"m/s"))       == Dimensions(m=2, s=-2)

    # Parsing tests
    @test ud"1.0" == ud""
    @test q"5 kg/s" == 5ud"kg/s"
    @test uparse("1.0") == ud""
    @test qparse("10 km/hr") == 10*ud"km/hr"
    @test ud"%" == ud"percent"
    @test q"1%" == 0.01ud""
    @test q"1.0" == 1.0ud""
    @test qparse("1%") == 0.01ud""
    @test qparse("1.0") == 1.0ud""
    @test qparse("5  5kg") == 25ud"kg"

    #Test showerror
    testio = IOBuffer()

    showerror(testio, ConversionError(ud"m/s", ud"m"))
    @test String(take!(testio)) == "ConversionError: Cannot convert unit 'm' to target unit 'm/s' due to a dimension mismatch of 's'"

    showerror(testio, DimensionError(dimension(ud"m/s")))
    @test String(take!(testio)) == "DimensionError: m/s is not dimensionless"

    showerror(testio, DimensionError(1ud"m/s"))
    @test String(take!(testio)) == "DimensionError: 1.0 m/s is not dimensionless"

    showerror(testio, DimensionError((dimension(ud"m/s"), dimension(ud"s/m"))))
    @test String(take!(testio)) == "DimensionError: (m/s, s/m) have incompatible dimensions"

    showerror(testio, NotScalarError(ud"°C"))
    @test String(take!(testio)) == "NotScalarError: °C cannot be treated as scalar, operation only valid for scalar units"

    showerror(testio, NotDimensionError(ud"kPa"))
    @test String(take!(testio)) == "NotDimensionError: kPa cannot be treated as dimension, operation only valid for dimension units"
end

@testset "Static unit functionality" begin
    #Test promotion rules
    q1 = 5.0u"km/hr" |> u"km/hr"
    q2 = 20.0*u"m/s"
    q3 = 10.0u"kg/s"

    @test eltype([q1,q1]) <: Quantity{Float64, typeof(u"m/s")} #StaticUnits preserved
    @test eltype([q1,q2]) <: Quantity{Float64, typeof(dimension(u"m/s"))} #StaticUnits and StaticDims promote to StaticDims if dimension is the same
    @test eltype([q1,q2,q3]) <: Quantity{Float64, <:Dimensions} #Different dimensions promote to "Dimensions"
    @test eltype([u"m/s", u"kg/hr"]) <: Units{Dimensions{FixRat32}, AffineTransform{Float64}}
    @test eltype([u"m/s", ud"m/s"]) <: Units{Dimensions{FixRat32}, AffineTransform{Float64}}
    @test eltype([dimension(u"m/s"), dimension(u"kg/hr")]) <: Dimensions{FixRat32}
    @test eltype([dimension(u"m/s"), dimension(ud"m/s")]) <: Dimensions{FixRat32}
    @test eltype([u"m/s", u"m/s"]) <: Units{typeof(dimension(u"m/s")), AffineTransform{Float64}}
    #@test eltype([dimension(u"m/s"), dimension(u"m/s")]) <: StaticDims

    #Addition/Sybtraction preserves static unit information but Multiplication/Division don't
    @test (1u"m/s" + 1ud"m/s") isa Quantity{Float64, <:StaticDims}
    @test (1u"m/s" - 1ud"m/s") isa Quantity{Float64, <:StaticDims}
    @test (1u"m/s" * 1ud"m/s") isa Quantity{Float64, <:Dimensions}
    @test (1u"m/s" / 1ud"m/s") isa Quantity{Float64, <:Dimensions}
    @test (1ud"m/s" + 1u"m/s") isa Quantity{Float64, <:StaticDims}
    @test (1ud"m/s" - 1u"m/s") isa Quantity{Float64, <:StaticDims}
    @test (1ud"m/s" * 1u"m/s") isa Quantity{Float64, <:Dimensions}
    @test (1ud"m/s" / 1u"m/s") isa Quantity{Float64, <:Dimensions}


    #Ustrip tests
    x = 1.3u"km/s^2" |> u"km/s^2"
    @test ustrip(x) == 1.3
    @test dstrip(x) == 1300  # SI base units
    @test x == q"1.3km/s^2"
    @test abs(x) === 1.3u"km/s^2"

    y = 0.9u"sqrt(mΩ)"
    @test FlexUnits.dimval(dimension(y)) == dimension(u"(m*kg^(1/2))/(s^(3/2)*A)")
    @test dstrip(y) ≈ 0.02846049894151541
    @test y ≈ q"(0.9*sqrt(mΩ))"

    y = BigFloat(0.3) * u"mΩ"
    @test typeof(y) == Quantity{BigFloat, StaticDims{FlexUnits.dimval(dimension(y))}}
    @test dstrip(y) ≈ 0.0003

    #Mixed conversions with dynamic units
    y32 = convert(Quantity{Float32, Units{Dimensions{DEFAULT_RATIONAL}, AffineTransform}}, y)
    @test typeof(y32) == Quantity{Float32, Units{Dimensions{DEFAULT_RATIONAL}, AffineTransform}}

    z = 1.0*u"yr"
    @test dstrip(z) ≈ 60 * 60 * 24 * 365.25
    @test z == 1.0*uparse("yr")
    @test z == qparse("1yr")
    @test 1/z == ubase(qparse("1/yr"))
    @test ubase(z) == ubase(qparse("1*yr"))
    @test qparse("yr") == 1*ud"yr"

    #Mathematical operations
    xp = 1u"percent"
    xv = 1u"m/s"
    @test 1u"kg/s" + 1u"kg/s" === 2u"kg/s"
    @test 1u"km/hr" - 1u"km/hr" === 0u"km/hr"
    @test 5.0u"kW"/(5.0u"kW") === 1.0u""
    @test 2.0u"m"*2.0u"m" === 4.0u"m^2"
    @test xv*1 === 1u"m/s"
    @test xv*1 !== 1u"m/s"|>u"m/s"
    @test xv*1 === ubase(1u"m/s")
    @test xp*1 == 0.01*ud""
    @test xv*xv == 1ud"m^2/s^2"
    @test *(xv,xv,xv) == 1u"m^3/s^3"
    @test cbrt(*(xv,xv,xv)) == 1u"m/s"
    @test u"m/s" / unit(1u"m/s") == u""
    @test cbrt(u"m^3/s^3") == u"m/s"
    @test abs2(dimension(u"m/s")) == dimension(u"m^2/s^2")
    @test (1.0u"m/s")' == 1.0u"m/s"

    @test xv/1 == 1u"m/s"
    @test xp/1 == 0.01*u""
    @test xv/xv == 1u""

    @test sqrt(4*xv) == 2u"m^0.5/s^0.5"
    @test (4*xv)^0.5 == 2u"m^0.5/s^0.5"
    @test (2*xv)^2 == 4u"m^2/s^2"

    @test (1.0u"m")^0 === 1.0u""
    @test (1.0u"m")^1 === 1.0u"m"
    @test (1.0u"m")^2 === 1.0u"m^2"
    @test (1.0u"m")^3 === 1.0u"m^3"
    @test (1.0u"m")^4 === 1.0u"m^4"
    @test (1.0u"m")^(-1) === 1.0u"1/m"
    @test (1.0u"m")^(-2) === 1.0u"m^(-2)"
    @test (1.0u"m")^(-3) === 1.0u"1/m^3"


    #NoDims operations (pseudo static)
    @test 1NoDims() == 1
    @test 1 == 1NoDims()
    @test 1NoDims() + 1u"" == 2
    @test 1u"" + 1NoDims() == 2
    @test inv(1NoDims()) == 1NoDims()

    #Directly test math due to the fact that promotion rules often skip this
    @test dimension(ud"m/s") * NoDims() == dimension(ud"m/s")
    @test NoDims() * dimension(ud"m/s") == dimension(ud"m/s")
    @test dimension(ud"m/s") / NoDims() == dimension(ud"m/s")
    @test NoDims() / dimension(ud"m/s") == inv(dimension(ud"m/s"))
    @test NoDims() * NoDims() == NoDims()
    @test NoDims() / NoDims() == NoDims()

end

@testset "Type conversions" begin
    d = Dimensions{Rational{Int16}}(kg=2)
    d32 = convert(Dimensions{Rational{Int32}}, d)
    @test typeof(d) == Dimensions{Rational{Int16}}
    @test typeof(d32) == Dimensions{Rational{Int32}}
    @test convert(Quantity{Float64, typeof(ud"m/s")}, 1.0) isa Quantity{Float64, Units{Dimensions{FixRat32}, AffineTransform{Float64}}}
    @test convert(Quantity{Float64, FlexUnits.dimtype(ud"m/s")}, 1.0) isa Quantity{Float64, Dimensions{FixRat32}}

    # Should not change:
    @test convert(Dimensions{Rational{Int16}}, d) === d

    #Quantity type conversions
    q = Quantity(0.5, d)
    q32_32 = convert(Quantity{Float32,Dimensions{Rational{Int32}}}, q)
    @test typeof(q) == Quantity{Float64,Dimensions{Rational{Int16}}}
    @test typeof(q32_32) == Quantity{Float32,Dimensions{Rational{Int32}}}
    @test ustrip(q) == 0.5
    @test ustrip(q32_32) == 0.5
    @test typeof(ustrip(q)) == Float64
    @test typeof(ustrip(q32_32)) == Float32
    @test dimension(q32_32) == convert(typeof(dimension(q32_32)), dimension(q))
    @test convert(Quantity, q) === q
    @test convert(Quantity{Float64, Units{DEFAULT_DIM_TYPE, AT}}, ubase(1ud"kg")) isa Quantity{Float64, Units{DEFAULT_DIM_TYPE, AT}}

    #Static unit type conversions
    @test convert(Quantity{Int64, typeof(u"m/s")}, 1u"m/s") isa Quantity{Int64, typeof(u"m/s")}
    @test convert(Quantity{Int64, typeof(dimension(u"m/s"))}, 1u"m/s") isa Quantity{Int64, typeof(dimension(u"m/s"))}
    @test_throws ConversionError convert(Quantity{Float64, U"m/s"}, 1u"kg/hr")
    @test_throws ConversionError convert(Quantity{Int64, D"m/s"}, 1u"kg/hr")

    # Test that regular type promotion applies:
    q = Quantity(2, d)
    @test typeof(q) == Quantity{Int64,typeof(d)}
    @test typeof(q ^ 2) == Quantity{Int64,typeof(d)}
    @test typeof(0.5 * q) == Quantity{Float64,typeof(d)}
    @test typeof(inv(q)) == Quantity{Float64,typeof(d)}

    # Test conversion of unit types
    @test convert(DEFAULT_DIM_TYPE, ud"m") === Dimensions(m=1)
    @test_throws NotDimensionError convert(DEFAULT_DIM_TYPE, ud"mm")
    @test convert(Units{DEFAULT_DIM_TYPE, AT}, ubase(2ud"m")) == Units(tobase=AffineTransform(scale=2.0, offset=0.0), dims=dimension(ud"m"))
    @test_throws NotScalarError convert(Units{DEFAULT_DIM_TYPE, AT}, quantity(2, ud"°C"))
    @test convert(Quantity{Float64, DEFAULT_DIM_TYPE}, 2ud"m") === Quantity{Float64, DEFAULT_DIM_TYPE}(2.0, dimension(ud"m"))
    @test_throws NotScalarError convert(Quantity{Float64, DEFAULT_DIM_TYPE}, ud"°C")
    @test promote_type(Quantity{Float32, DEFAULT_DIM_TYPE}, Quantity{Float64, DEFAULT_UNIT_TYPE}) == Quantity{Float64, DEFAULT_DIM_TYPE}
    @test promote_type(Quantity{Float64, typeof(ud"m/s")}, Float64) == Quantity{Float64, typeof(dimension(ud"m/s"))}
    @test promote_type(Quantity{Float32, typeof(ud"m/s")}, Float64) == Quantity{Float64, typeof(dimension(ud"m/s"))}
    @test promote_type(FlexQuant{Matrix{Float32}, typeof(ud"m/s")}, Matrix{Float64}) == FlexQuant{Matrix{Float64}, typeof(dimension(ud"m/s"))}
    @test promote_type(typeof(π), Quantity{Float64, D""}) == Quantity{Float64, D""} 
    @test promote_type(typeof(π), FlexQuant{Float64, D""}) == Quantity{Float64, D""} 
    @test promote_type(typeof(π), Quantity{Float64, Dimensions{FixRat32}}) == Quantity{Float64, Dimensions{FixRat32}}
    @test_throws "Cannot promote NoDims" promote_type(typeof(π), Quantity{Float64, D"m"})

    #Conversions of transform types
    @test convert(AffineTransform{Float64}, NoTransform()) == AffineTransform{Float64}(scale=1, offset=0)
    @test convert(NoTransform, FlexUnits.tobase(u"s")) == NoTransform()
    @test_throws ArgumentError convert(NoTransform, FlexUnits.tobase(u"km"))
    @test convert(ExpAffTransform{Int64}, FlexUnits.tobase(Np(u"kg"))) == ExpAffTransform{Int64}(scale=1, offset=0)
    @test_throws ArgumentError convert(NoTransform, FlexUnits.tobase(Np(u"kg")))

    # Test that adding different dimension subtypes still works
    @test 1*Dimensions{Int64}(m=1) + 1ud"m" == 2ud"m"

    # Tests on conversions between static/dynamic units and dimensions
    @test convert(D"m/s", u"m/s") == dimension(u"m/s")
    @test convert(Dimensions{FixRat32}, u"m/s") == dimval(u"m/s")
    @test convert(U"m/s", u"km/hr")  === u"km/hr"
    @test convert(U"m/s", ud"km/hr") === u"km/hr"
    @test convert(U"m/s", dimension(ud"km/hr")) == u"m/s"
    @test convert(Units{Dimensions{FixRat32}, AffineTransform{Float64}}, u"km/hr") == ud"km/hr"

    @test_throws ConversionError convert(U"kg/s", u"m/s")
    @test_throws ConversionError convert(D"m/s", u"kg/s")
    @test_throws ConversionError convert(U"kg/s", ud"m/s")
    @test_throws ConversionError convert(D"m/s", ud"kg/s")
    @test_throws NotDimensionError convert(D"m/s", u"km/hr")
    @test_throws NotDimensionError convert(Dimensions{FixRat32}, u"km/hr")

    #Promotions
    @test typeof(promote(Quantity(5, ud"kg/s"), Quantity(6.0, ud"km/hr"))) <: NTuple{2, Quantity{Float64, Units{Dimensions{FixRat32}, AffineTransform{Float64}}}}
    @test promote(D"kg/s"(), NoDims()) isa Tuple{Dimensions{FixRat32}, Dimensions{FixRat32}}
    @test promote(Dimensions{FixRat32}(), NoDims()) isa Tuple{Dimensions{FixRat32}, Dimensions{FixRat32}}

    # Automatic conversions via constructor:
    for T in [Float16, Float32, Float64, BigFloat], R in [DEFAULT_RATIONAL, Rational{Int16}, Rational{Int32}]
        D = Dimensions{R}
        q = Quantity{T,D}(2, D(m=1.5))
        @test typeof(q) == Quantity{T,D}
        @test typeof(ustrip(q)) == T

        # Now, without R, the default will be DEFAULT_DIM_BASE_TYPE:
        q = Quantity{T}(2, D(m=1.5))
        @test typeof(q) == Quantity{T,D}
        @test typeof(ustrip(q)) == T

        # Just dimensions:
        d = D(m=1.5)
        @test typeof(d) == D
    end
end


@testset "Unit conversions (uconvert)" begin
    U = typeof(first(values(UnitRegistry.UNITS)))
    @test uconvert(ud"nm", 5e-9ud"m") ≈ (5e-9ud"m" |> ud"nm") ≈ 5ud"nm"
    @test_throws ConversionError uconvert(ud"nm*J", 5e-9ud"m")

    #Generating transforms
    @test uconvert(u"kg/hr", u"kg/s") == AffineTransform(3600.0, 0.0)
    @test uconvert(u"kg/s" |> u"kg/hr", 1.0) == 3600.0
    @test uconvert(dimension(u"kg/s"), u"kg/hr") == FlexUnits.tobase(u"kg/hr")

    #dconvert and similar
    @test dconvert(u"kg/s", 5.0u"kg/hr") == ubase(5.0u"kg/hr")
    @test ustrip(u"kg/s", 5.0ud"kg/hr") ≈ 5/3600
    @test ustrip([u"kg/hr", u"m^3/hr"], [1.0u"kg/s",2.0u"L/s"]) ≈ [3600, 7.2]
    @test scalar(1.0u"") == 1.0
    @test_throws DimensionError scalar(1.0u"m/s")

    # Types:
    @test typeof(uconvert(ud"nm", 5e-9ud"m")) <: Quantity{Float64, U}
    @test typeof(uconvert(ud"nm", Quantity(5e-9, ud"m"))) <: Quantity{Float64, U}
    @test uconvert(ud"nm", Quantity(5e-9, ud"m")) ≈ 5ud"nm"

    @test dimension(1ud"m" |> ud"nm")[:m] == 1


    # Different types require converting both arguments:
    q = Quantity{Float16}(1.5ud"g")
    @test q isa Quantity{Float16}

    # Broadcasting conversions over Arrays
    x = [1.0, 2.0, 3.0] .* Quantity(1, ud"kg")
    x2 = x .|> ud"g"
    @test typeof(x2) <: Vector{<:Quantity{Float64,<:Units{<:Any}}}
    @test x2[2] ≈ (2000ud"g")

    #Dimension validation
    @test ustrip(5u"kJ" |> D"kJ") ≈ 5000
    @test ustrip(D"kJ", 5u"kJ") ≈ 5000
    @test uconvert(D"kJ", 5u"kJ")  isa Quantity{Float64, D"J"}
    @test u"kJ"|>D"kJ" == AffineTransform{Float64}(scale=1000)

end

@testset "Unit Simplification" begin
    @test (q = 1u"kg/L"*9.81u"m/s^2"*100u"cm" |> simplify; ustrip(q) ≈ 9810.0 && unit(q).symbol == :Pa)
    @test (q = 5u"W"*1u"Ω" |> simplify; ustrip(q) ≈ 5.0 && unit(q).symbol == :V²)
    @test (q = 10u"Pa"/1u"s"|> simplify; ustrip(q) ≈ 10.0 && unit(q).symbol == Symbol("Pa/s"))
    @test (q = 10u"Pa"*1u"s"|> simplify; ustrip(q) ≈ 10.0 && unit(q).symbol == Symbol("(Pa s)"))
    @test (q = 10u"V^2"/1u"kg"|> simplify; ustrip(q) ≈ 10.0 && unit(q).symbol == Symbol("V²/kg"))
    @test (q = 10u"V^2"/1u"N" |> simplify; ustrip(q) ≈ 10.0 && unit(q).symbol == Symbol("m/F"))
    @test (q = 5u"J/(mol*K)"*1u"cd" |> simplify; ustrip(q) ≈ 5.0 && unit(q).symbol == Symbol("(J cd)/(K mol)"))
    @test (q = log(100u"W") |> simplify; ustrip(q) ≈ 20.0 && unit(q).symbol == Symbol("dB(W)"))

    @test unit(simplify((5u"m/s")^2, [ud"(km/hr)"])).symbol == Symbol("(km/hr)²")
    @test unit(simplify((5u"m/s")^2, [ud"km/hr"])).symbol == Symbol("(km/hr)²")
    @test unit(simplify((5u"m s")^2, [ud"km hr"])).symbol == Symbol("(km hr)²")
    @test unit(simplify((5u"m*s")^2, [ud"km*hr"])).symbol == Symbol("(km*hr)²")
    @test unit(simplify((5u"m")^2, [ud"km "])).symbol == Symbol("(km )²")
    @test unit(simplify((5u"m^2")^2, [ud"km^2"])).symbol == Symbol("(km^2)²")
    @test unit(simplify(1dB())).symbol == Symbol("dB()")

    set_preferred_unit(u"kPa")
    @test (q = 1u"kg/L"*9.81u"m/s^2"*100u"cm" |> simplify; ustrip(q) ≈ 9.810 && unit(q).symbol == :kPa)

    display_simplified_units(true)
    @test string(1u"kg/L"*9.81u"m/s^2"*100u"cm") == "9.81 kPa"

    set_preferred_unit(u"km")
    @test string(1u"m") == "0.001 km"

    set_preferred_unit(u"Pa")
    set_preferred_unit(u"m")

    @test_logs (:warn, r"^Setting non-scalar unit") set_preferred_unit(u"°C")
    @test string(0u"K") == "-273.15 °C"
    @test string(5u"J/K") == "5.0 J/°C"
    @test string(5u"K"^2) == "5.0 °C²"

    set_preferred_unit(u"K")
    @test string(5u"K"^2) == "5.0 K²"

    display_simplified_units(false)
end


@testset "Logarithmic Units" begin
    q1 = 5u"kg"
    q2 = 2u"s"
    q3 = 5u""

    lq1 = log(q1)
    lq2 = log(q2)
    lq3 = log(q3)

    #Logarithmic identities
    @test lq1 + lq2 ≈ log(q1*q2)
    @test lq1 + log(5) ≈ log(q1*5)
    @test log(5) + lq1 ≈ log(5*q1)

    @test lq1 - lq2 ≈ log(q1/q2)
    @test lq1 - log(5) ≈ log(q1/5)
    @test log(5) - lq1 ≈ log(5/q1)

    @test lq1*2 ≈ log(q1^2)
    @test 2*lq1 ≈ log(q1^2)
    @test lq1/2 ≈ log(sqrt(q1))

    @test exp(lq1) ≈ q1

    #Linear addition/subtraction of logarithmic units
    @test lq1 ⊕ lq1 ≈ log(exp(lq1) + exp(lq1))
    @test 5 ⊕ lq3 ≈ log(exp(5) + exp(lq3))
    @test lq3 ⊕ 5 ≈  log(exp(lq3) + exp(5))
    @test_throws DimensionError lq1 ⊕ lq2

    @test lq1 ⊖ lq1 ≈ log(exp(lq1) - exp(lq1))
    @test 5 ⊖ lq3 ≈ log(exp(5) - exp(lq3))
    @test lq3 ⊖ 1 ≈ log(exp(lq3) - exp(1))
    @test_throws DimensionError lq1 ⊖ lq2
    @test_throws DomainError lq3 ⊖ 5
    @test_throws DomainError lq3 ⊖ log(10u"")

    #Unit Conversions
    @test ustrip(20dB(u"J") |> u"J") ≈ 100
    @test ustrip(20dB(u"J") |> D"kJ") ≈ 100
    @test ustrip(100u"J" |> dB(u"J")) ≈ 20
    @test ustrip(20dB(u"J") |> dB(u"kJ")) ≈ -10
    @test (20dB(u"J") |> D"kJ") isa Quantity{<:Real, D"J"}
    @test (20dB(u"J") |> u"J") isa Quantity
    @test (100u"J" |> dB(u"J")) isa LogQuant
    @test (20dB(u"J") |> dB(u"kJ")) isa LogQuant
    @test_throws ConversionError 20dB(u"m^2") |> dB(u"m")

    #Type conversions
    @test convert(Quantity{Float64, Units{D"kg/hr", AffineTransform{Float64}}}, 1u"kg/hr") isa Quantity{Float64, <:Units}
    @test convert(Quantity{Float64, Units{D"kg/hr", AffineTransform{Float64}}}, 1dB(u"kg/hr")) isa Quantity{Float64, <:Units}
    @test convert(Quantity{Float64, D"kg/hr"}, 1dB(u"kg/s")) isa Quantity{Float64, D"kg/hr"}
    @test convert(LogQuant{Float64, D"kg/hr"}, 1u"kg/s") isa LogQuant{Float64, D"kg/hr"}
    @test convert(Quantity{Float64, D"kg/hr"}, 1dB(u"kg/s")) == ubase(1dB(u"kg/s"))
    @test convert(LogQuant{Float64, D"kg/hr"}, 1u"kg/s") == logubase(1u"kg/s")
    @test convert(FlexQuant{Float64, D"kg/hr"}, 1dB(u"kg/s")) == ubase(1dB(u"kg/s"))
    @test LogQuant{Float64}(10u"kg") ≈ 10dB(u"kg")
    @test FlexQuant{Float64, D"kg"}(10dB(u"kg")) ≈ 10u"kg"
    @test quantity(10dB(u"kg")) ≈ 10u"kg"
    @test logquant(10u"kg") ≈ 10dB(u"kg")
    @test logquant(10dB(u"s")) ≈ log(10u"s")

    #Informative errors thrown for ambiguous operations (mixed log-linear types)
    @test_throws DimensionError lq1 + q2
    @test_throws DimensionError q1 + lq2
    @test_throws DimensionError lq1 - q2
    @test_throws DimensionError q1 - lq2

    #Multiplying and dividing LoqQuant by Quantity
    @test exp(lq1 * scalar(q2 / q2)) ≈ q1
    @test_throws DimensionError exp(q1 * lq2 / q1)
    @test_throws DimensionError exp((lq1 / q2) * q2)

    #Miscillaneous tests
    @test ubase(lq1)*q2 ≈ q1*q2
    @test logubase(q1) + lq2 ≈ lq1 + lq2
    @test 0*Np(5u"kg") == log(5u"kg")
    @test 20dB(u"m") == log(100u"m")

    @test 5u"kPa" |> dB(u"Pa") ≈ log(5000u"Pa")
    @test dstrip(20dB(u"J")) ≈ 100

    @test (logquant(10, dB(u"V")) + 1) ≈ log(quantity(10, dB(u"V"))) + 1
    @test ustrip(u"", logubase(10, dB(u""))) ≈ 10
    @test ustrip(u"", logubase(log(10), u"")) ≈ 10
    @test ustrip(u"", logubase(100, u"%")) ≈ exp(1)
    @test ustrip(u"", logubase(1, D""())) ≈ exp(1)

    @test_throws DimensionError 5u""*(5dB(u"m"))
    @test_throws DimensionError (5u"")*dB(u"W")
    @test (5u"m")*dB() == (5u"m")*(1dB())

    #Practical test, linear sound wave propagation
    α = 20dB()/(1u"m")
    r = 1u"m"
    @test exp(α*r) ≈ 100.0
    @test exp(α*r + 10dB(u"Pa")) ≈ 1000u"Pa"

    α = 20(dB()/u"m")
    r = 1u"m"
    @test exp(α*r) ≈ 100.0
    @test exp(α*r + 10dB(u"Pa")) ≈ 1000u"Pa"

    #Conversion table test
    λ = Units(5*u"m", :λ)
    c = 1500*u"m/s"
    f = 2*π*c/(1λ)

    u1 = dB()/λ
    @test ustrip(u1, 1*(dB()/λ)) ≈ 1.0
    @test ustrip(u1, 1*(dB()/u"m")) ≈ ustrip(u"m", 1λ)
    @test ustrip(u1, (c/λ)*(dB()/u"m*Hz")) ≈ ustrip(u"m/s", c)
    @test ustrip(u1, 1(Np()/u"m")) ≈ 10ustrip(u"m", 1λ)/log(10)

    u2 = dB()/u"m"
    @test ustrip(u2, 1(dB()*u"1/m")) ≈ 1.0
    @test ustrip(u2, 1(inv(λ)*dB())) ≈ ustrip(λ, 1u"m")
    @test ustrip(u2, (c/λ)*(dB()*u"1/(m*Hz)")) ≈ ustrip(u"Hz", c/λ)
    @test ustrip(u2, (c/λ)*(u"1/(m*Hz)"*dB())) ≈ ustrip(u"Hz", c/λ)
    @test ustrip(u2, 1(Np()*u"1/m")) ≈ 10/log(10)

    u3 = Np()/u"m"
    @test exp(1u"m"*u3) ≈ exp(1.0)
    @test exp(u3*1u"m") ≈ exp(1.0)
    @test exp(u3/(1u"1/m")) ≈ exp(1.0)

    #Practical sanity test, log-mean temperature difference
    UA  = 10u"W/K"
    ΔT1 = 5u"K"
    ΔT2 = 3u"K"
    Q = 10*((5-3)/(log(5/3)))u"W" #LMTD formula with direct numbers
    @test UA*(ΔT1 - ΔT2)/log(ΔT1/ΔT2) ≈ Q
    @test UA*(ΔT1 - ΔT2)/(log(ΔT1) - log(ΔT2)) ≈ Q
    @test UA*(ΔT1 - ΔT2)*inv(log(ΔT1/ΔT2)) ≈ Q
    @test (log(ΔT1) - log(ΔT2))/(UA*(ΔT1 - ΔT2)) ≈ inv(Q)

    #Other operations
    @test 1/(log(ΔT1)-log(ΔT2)) ≈ 1/log(ustrip(ΔT1)/ustrip(ΔT2))
    @test convert(Float64, log(ΔT1)-log(ΔT2)) ≈ log(ustrip(ΔT1)/ustrip(ΔT2))
    @test convert(Float64, 1*(log(ΔT1)-log(ΔT2))) ≈ log(ustrip(ΔT1)/ustrip(ΔT2))

end

@testset "QuantFieldArray" begin
    import FlexUnits: DimsMod, QuantFieldVector, QuantFieldMatrix

    @kwdef struct ValveState{T} <: QuantFieldVector{3,T}
        x :: Quantity{T, D"m"} #Position
        v :: Quantity{T, D"m/s"} #Velocity
        z :: Quantity{T, D"m"} #Internal state position
    end

    state = ValveState{Float64}(0,1,0.1)

    @test state.x === 0.0u"m"
    @test state.v === 1.0u"m/s"
    @test (2.0 .* state).z === 0.2u"m"
    @test state[1] === 0.0

    d_state = DimsMod{D"1/s"}(ValveState,
        x = 0.0u"m/s",
        v = 1.0u"m/s^2",
        z = 0.1u"m/s"
    )
    @test d_state.x === 0.0u"m/s"
    @test d_state.v === 1.0u"m/s^2"
    @test d_state[1] === 0.0

    @kwdef struct HeightVelocityJac{T} <: QuantFieldMatrix{2,2,T}
        dhh :: Quantity{T, D"1/s"}
        dvh :: Quantity{T, D""}
        dhv :: Quantity{T, D"m/s"}
        dvv :: Quantity{T, D"1/s"}
    end

    jac = HeightVelocityJac{Float64}(0, -0.2, 0.2, -0.1)
    @test jac.dhh === 0.0u"1/s"
    @test jac[2,1] === -0.2
end

@testset "Additional tests of FixedRational" begin
    #Tests were basically copied from DynamicQuantities, since FixedRational isn't its own package
    @test convert(Int64, FixedRational{1000,Int64}(2 // 1)) == 2
    @test convert(Int32, FixedRational{1000,Int64}(3 // 1)) == 3
    @test convert(Bool, FixedRational{6,Int8}(1//1)) === true
    @test convert(Bool, FixedRational{6,Int8}(0//1)) === false
    @test convert(FixedRational{100, Int32}, FixedRational{1000}(10)) === FixedRational{100, Int32}(10)

    #Test promotion through mathematical operators
    @test FixedRational{1000}(10)*Float64(0.1) === Float64(1)
    @test FixedRational{1000}(10)*Float32(0.1) === Float32(1)
    @test FixedRational{1000}(10)*BigFloat(0.1) isa BigFloat
    @test FixedRational{1000}(10)*true == FixedRational{1000}(10)

    #Test mathematical operators
    @test FixedRational(0.1)/Float64(100) === Float64(0.001)
    @test FixedRational(0.1) / FixedRational(0.1) === FixedRational(1.0)
    @test FixedRational(0.1) - FixedRational(0.1) === FixedRational(0.0)
    @test FixedRational(0.1) - 0.1 === 0.0
    @test FixedRational(0.1) + FixedRational(0.1) === FixedRational(0.2)
    @test FixedRational(0.1) + 0.1 === 0.2
    @test inv(FixedRational(0.1)) === FixedRational(10.0)

    #Test Rounding
    @test round(Int32, FixedRational(10.2)) === Int32(10)
    @test round(Missing, FixedRational(10.2)) === missing

    #Test string conversion
    @test string(FixedRational(10.2)) == "51//5"
    @test string(FixedRational(10)) == "10"

    #Test conversions and rounding
    @test_throws InexactError convert(Int32, FixedRational{6,Int8}(2//3))
    @test_throws InexactError convert(Bool, FixedRational{6,Int8}(2//1))
    @test_throws "Refusing to" promote(FixedRational{10,Int}(2), FixedRational{4,Int}(2))

    f64 = FixedRational{10,Int}(2)
    f8  = FixedRational{10,Int8}(2)
    @test promote(f64, f8) == (2, 2)
    @test typeof(promote(f64, f8)) == typeof((f64, f64))
    @test typeof(promote(FixedRational{10,Int8}(2), FixedRational{10,Int8}(2))) == typeof((f8, f8))

    # Required to hit integer branch (otherwise will go to `literal_pow`)
    f(i::Int) = Dimensions(m=1, kg=-1)^i
    @test f(2) == Dimensions(m=2, kg=-2)

    # Null conversion
    @test typeof(FixedRational{10,Int}(FixedRational{10,Int}(2))) == FixedRational{10,Int}

    # Conversion to Rational without specifying type
    @test convert(Rational, FixedRational{6,Int8}(2)) === Rational{Int8}(2)

    # Promotion rules
    @test promote_type(Float64, typeof(f64)) == Float64
    @test promote_type(Bool, typeof(f64)) == typeof(f64)
    @test promote_type(FixedRational{10,Int64},FixedRational{10,BigInt}) == FixedRational{10,BigInt}
    @test promote_type(Rational{Int8}, FixedRational{12345,Int}) == Rational{Int}
    @test promote_type(Int8, FixedRational{12345,Int}) == FixedRational{12345,Int}
    @test promote_type(FixedRational{1000}, Irrational) == Real
    @test promote_type(FixedRational{1000}, BigFloat) == BigFloat

    # Bug where user would create a FixedRational{::Type{Int32}, ::Int64} and get stack overflow,
    # because the stored type was FixedRational{::Type{Int32}, ::Int32}
    x = 10ud"m"
    user_quantity = Quantity(10.0, Dimensions{FixedRational{25200,Int32}}(1, 0, 0, 0, 0, 0, 0))
    @test x == user_quantity
end

#Register a new affine unit (and verify re-registering)
register_unit("psig" => Units(tobase=AffineTransform(scale=uscale(ud"psi"), offset=101.3ud"kPa"), dims=ud"Pa"))

LogUnitRegistry.register_unit("dB_V" => dB(u"V"))

@testset "Registration tests" begin
    #Test re-registering and verify that the unit exists
    register_unit("psig" => Units(tobase=AffineTransform(scale=uscale(ud"psi"), offset=101.3ud"kPa"), dims=ud"Pa"))
    @test 0*ud"psig" == 101.3ud"kPa"
    @test q"0psig" == 101.3ud"kPa"

    #Test registering a static unit
    @test register_unit("Rg" => 8.314u"J/mol/K") isa AbstractDict

    #Test registration for a different registry base type
    IntDimType = Dimensions{Int32}
    reg = RegistryTools.PermanentDict{Symbol, Units{IntDimType, AffineTransform{Float64}}}()
    reg = RegistryTools.registry_defaults!(reg)
    @test reg[:m]  == Units(tobase=AffineTransform{Float64}(), dims=IntDimType(m=1), symbol=:m)
    @test reg[:kg] == Units(tobase=AffineTransform{Float64}(), dims=IntDimType(kg=1), symbol=:kg)

    #Test reregistration of a unit
    @test LogUnitRegistry.register_unit("db_V" => dB(u"V")) isa AbstractDict
    @test LogUnitRegistry.u"dB_V" == dB(u"V")
    @test LogUnitRegistry.register_unit("dB_J" => dB(u"J")) isa AbstractDict
    @test LogUnitRegistry.register_unit("Rg" => 8.314u"J/mol/K") isa AbstractDict

    #Validate appropriate types are returned from expressions
    @test 5*LogUnitRegistry.u"dB_V" isa LogQuant
    @test 5*LogUnitRegistry.u"V" isa Quantity
    @test 5*LogUnitRegistry.u"V" |> LogUnitRegistry.u"dB_V" isa LogQuant
    @test 5*LogUnitRegistry.ud"dB_V" isa LogQuant
    @test 5*LogUnitRegistry.ud"V" isa Quantity
end
