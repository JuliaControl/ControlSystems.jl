using Test, LinearAlgebra
using GenericSchur # Required for the Schur decomposition of BigFloat matrices in slow_fast and modal_reduction
@testset "test_matrix_comps" begin
A = [-0.21 0.2; 0.2 -0.21]
B = 0.01*[1 0; 0 1]
C = [1 0; 0 1]
D = 0
sys = ss(A,B,C,D)
sysr, G = balreal(sys)

@test gram(sysr, :c) ≈ diagm(G)
@test gram(sysr, :o) ≈ diagm(G)
@test sort(poles(sysr), by=real) ≈ sort(poles(sys), by=real)

@testset "det" begin
    detsys = det(sys)
    w = 0.1
    @test freqresp(detsys, w)[1] ≈ det(freqresp(sys, w))
end

sysb,T = ControlSystemsBase.balance_statespace(sys)
@test similarity_transform(sysb, T) ≈ sys
Ab,Bb,Cb,T = ControlSystemsBase.balance_statespace(A,B,C)

sysbb,Tb = ControlSystemsBase.balance_statespace(big(1.0)*sys)
@test Tb ≈ T
@test sysbb ≈ sysb


@test Ab*T ≈ T*A
@test Bb ≈ T*B
@test Cb*T ≈ C

@test sysb.A ≈ Ab
@test similarity_transform(sysb, T) ≈ sys

@test dcgain(sys) ≈ dcgain(sysb)


U = svd(randn(2,2)).U
syst = similarity_transform(sys, U, unitary = true)
Ab,Bb,Cb,Db = ssdata(syst)
@test Ab ≈ U'A*U
@test Bb ≈ U'B
@test Cb ≈ C*U

sysd = ss(A,B,C,D,1)
sysdb, _ = balance_statespace(sysd)
@test dcgain(sysd) ≈ dcgain(sysdb)


@test ControlSystemsBase.balance_transform(A,B,C) ≈ ControlSystemsBase.balance_transform(sys)

@testset "similarity transform" begin
    @info "Testing similarity transform"
    T = randn(3,3)
    sys1 = ssrand(1,1,3)
    sys2 = ControlSystemsBase.similarity_transform(sys1, T)
    T2 = find_similarity_transform(sys1, sys2)
    @test T2 ≈ T atol=1e-8

    T3 = find_similarity_transform(sys1, sys2, :ctrb)
    @test T3 ≈ T atol=1e-8

end

W = [1 0; 0 1]
@test covar(sys, W) ≈ [0.002560975609756 0.002439024390244; 0.002439024390244 0.002560975609756]
D2 = [1 0; 0 1]
@test covar(ss(A,B,C,D2, 1), W) ≈ [1.000110108378310 -0.000010098377310; -0.000010098377310 1.000110108378310]
# Direct term means infinite covariance
@test covar(ss(A,B,C,D2), W) ≈ [Inf Inf; Inf Inf]

# No noise on second output should give finite variance
@test covar(ss(A,B,C,[1 0; 0 0]), W) ≈ [Inf Inf; Inf 0.002560975609756]

# Unstable system has inf covar
@test covar(ss([1 0; 0 1],B,C,0), W) == [Inf Inf; Inf Inf]

# Discrete system can have direct term
@test covar(ss(A,B,C,D2,0.1),W) ≈ [1.00011010837831 -1.0098377309782909e-5; -1.0098377309782909e-5 1.00011010837831]

# Static systems
R = fill(1.0,1,1)
@test covar(ss(2.0), R) == fill(Inf, 1, 1)
@test covar(ss(2.0, 0.2), R) == fill(4.0, 1, 1)


# TODO test in Julia 0.7 to see if supported
# # Test special matrices
As = sparse(A)
Bs = sparse(B)
Cs = sparse(C)
@test_logs (:warn, "Unable to balance state-space, returning original system") ControlSystemsBase.balance_statespace(As,Bs,Cs)
#
# @test Abs*Ts ≈ Ts*As
# @test Bbs ≈ Ts*Bs
# @test Cbs*Ts ≈ Cs

# Test special values
Ar = rationalize.(A)
Br = rationalize.(B)
Cr = rationalize.(Float64.(C))    # When did ever rationalize work on Int?
Arb,Brb,Crb,Tr = ControlSystemsBase.balance_statespace(Ar,Br,Cr)

@test Arb*Tr ≈ Tr*Ar
@test Brb ≈ Tr*Br
@test Crb*Tr ≈ Cr

Tr = randn(2,2)
syst = similarity_transform(sys, Tr)
@test sys.A*Tr ≈ Tr*syst.A
@test sys.B ≈ Tr*syst.B
@test sys.C*Tr ≈ syst.C


## stab_unstab
sys = ssrand(2,3,40, stable=false)
stab, unstab = stab_unstab(sys)
@test all(real(poles(stab)) .< 0)
@test all(real(poles(unstab)) .>= 0)
@test linfnorm(stab + unstab - sys)[1] < 1e-5

sys = ssrand(2,3,40, stable=false, Ts=1)
stab, unstab = stab_unstab(sys)
@test all(abs.(poles(stab)) .< 1)
@test all(abs.(poles(unstab)) .>= 1)
@test linfnorm(stab + unstab - sys)[1] < 1e-5


@testset "slow_fast and modal_reduction" begin
    # Two slow real poles, a lightly damped resonance and a fast real pole
    Λ = cat(-1.0, -2.0, [-0.1 50; -50 -0.1], -100.0; dims=(1,2))
    Tr = [1.0 0.3 -0.2 0.1 0.5; 0.2 1.0 0.4 -0.3 0.1; -0.1 0.5 1.0 0.2 -0.4; 0.3 -0.2 0.1 1.0 0.2; 0.4 0.1 -0.3 0.5 1.0]
    sys = ss(Tr*Λ/Tr, Tr*[1.0 0.5; -0.3 1.0; 0.8 0.2; 0.1 -0.6; 0.4 0.9], [1.0 0.2 -0.5 0.3 0.1; 0.0 1.0 0.4 -0.2 0.6]/Tr, [0.1 0.0; 0.0 0.2])
    w = exp10.(range(-2, 3, length=200))
    resp_err(a, b) = maximum(opnorm(freqresp(a, wi) - freqresp(b, wi)) for wi in w)
    sortp(p) = sort(p, by = x -> (abs(x), imag(x)))
    ωc = 10

    slow, fast, sep = slow_fast(sys, ωc)
    @test sortp(poles(slow)) ≈ [-1, -2]
    @test sortp(poles(fast)) ≈ [-0.1 - 50im, -0.1 + 50im, -100]
    @test iszero(slow.D)
    @test fast.D == sys.D
    @test 0 < sep <= 1
    @test resp_err(slow + fast, sys) < 1e-10

    # Modal coordinates
    sysr, T = modal_reduction(sys, ωc)
    @test sortp(poles(sysr)) ≈ [-1, -2]
    @test dcgain(sysr) ≈ dcgain(sys)
    @test resp_err(sysr, slow + ss(dcgain(fast))) < 1e-10
    @test T*sys.A ≈ sysr.A*T
    @test T*sys.B ≈ sysr.B

    sysr, T = modal_reduction(sys, ωc; residual=false)
    @test resp_err(sysr, slow + ss(sys.D)) < 1e-10
    @test T*sys.A ≈ sysr.A*T

    # Original coordinates
    sysr, T = modal_reduction(sys, ωc; coordinates=:original)
    @test sortp(poles(sysr)) ≈ [-1, -2]
    @test dcgain(sysr) ≈ dcgain(sys)
    states = [findfirst(!iszero, T[i, :]) for i in axes(T, 1)]
    @test T == I(sys.nx)[states, :]
    # The slow eigenvectors of A, restricted to x[states], are eigenvectors of sysr.A
    E = eigen(sys.A)
    for i in findall(abs.(E.values) .< ωc)
        v = E.vectors[states, i]
        @test sysr.A*v ≈ E.values[i]*v
    end

    sysr2, T2 = modal_reduction(sys, ωc; coordinates=:original, states=reverse(states))
    @test sortp(poles(sysr2)) ≈ [-1, -2]
    @test T2 == I(sys.nx)[reverse(states), :]
    @test resp_err(sysr2, sysr) < 1e-10

    sysr, T = modal_reduction(sys, ωc; coordinates=:original, residual=false)
    @test sortp(poles(sysr)) ≈ [-1, -2]
    @test sysr.B == sys.B[states, :]
    @test sysr.D == sys.D

    # The slow invariant subspace of a diagonal system is not a function of the fast state variable
    @test_throws ErrorException modal_reduction(ss(diagm([-1.0, -100.0]), ones(2), ones(1, 2), 0), ωc; coordinates=:original, states=[2])
    @test_throws ArgumentError modal_reduction(sys, ωc; coordinates=:original, states=[1])
    @test_throws ArgumentError modal_reduction(sys, ωc; coordinates=:original, states=[1, 1])
    @test_throws ArgumentError modal_reduction(sys, ωc; states=[1, 2])
    @test_throws ArgumentError modal_reduction(sys, ωc; coordinates=:balanced)
    @test_throws ArgumentError slow_fast(sys, 0)

    # All poles slow or all poles fast
    slow, fast, sep = slow_fast(sys, 1e6)
    @test slow.nx == 5 && fast.nx == 0 && sep == 1
    @test resp_err(slow + fast, sys) < 1e-10
    slow, fast, sep = slow_fast(sys, 0.1)
    @test slow.nx == 0 && fast.nx == 5
    for coordinates in (:modal, :original)
        sysr, T = modal_reduction(sys, 1e6; coordinates)
        @test resp_err(sysr, sys) < 1e-10
        sysr, T = modal_reduction(sys, 0.1; coordinates)
        @test sysr.nx == 0 && size(T) == (0, 5)
        @test dcgain(sysr) ≈ dcgain(sys)
    end

    # Discrete time, the natural frequency of a pole z is |log(z)|/Ts
    Ts = 0.005
    sysd = c2d(sys, Ts)
    slow, fast, sep = slow_fast(sysd, ωc)
    @test sortp(poles(slow)) ≈ exp.(Ts*[-2, -1])
    @test fast.nx == 3
    @test maximum(opnorm(freqresp(slow + fast, wi) - freqresp(sysd, wi)) for wi in w[w .< π/Ts]) < 1e-8
    for coordinates in (:modal, :original)
        sysr, T = modal_reduction(sysd, ωc; coordinates)
        @test isdiscrete(sysr)
        @test sortp(poles(sysr)) ≈ exp.(Ts*[-2, -1])
        @test dcgain(sysr) ≈ dcgain(sysd)
    end

    # Complex-coefficient system
    sysc = ss(diagm(ComplexF64[-1 + 1im, -50 + 2im, -3]), ones(3), ones(1, 3), 0)
    slow, fast, sep = slow_fast(sysc, ωc)
    @test sort(poles(slow), by=real) ≈ [-3, -1 + 1im]
    @test poles(fast) ≈ [-50 + 2im]
    @test resp_err(slow + fast, sysc) < 1e-10

    # BigFloat, the Schur decomposition requires GenericSchur
    sysb = big(1.0)*sys
    pb = sortp(poles(sysb))
    slow, fast, sep = slow_fast(sysb, ωc)
    @test eltype(slow.A) == eltype(fast.A) == BigFloat
    @test sortp(poles(slow)) ≈ pb[1:2]
    @test maximum(norm(freqresp(slow + fast, wi) - freqresp(sysb, wi)) for wi in w) < 1e-60
    for coordinates in (:modal, :original)
        sysr, T = modal_reduction(sysb, ωc; coordinates)
        @test eltype(sysr.A) == eltype(T) == BigFloat
        @test sortp(poles(sysr)) ≈ pb[1:2]
        @test dcgain(sysr) ≈ dcgain(sysb)
    end
end


sys = ss([1 0.1; 0 1], ones(2), [1. 0], 0)
sysi = ControlSystemsBase.innovation_form(sys, I, I)
@test sysi.A ≈ sysi.A
@test sysi.B ≈ [4.415675759647131
 48.334204475215365]

 sysi = innovation_form(sys)
 @test sysi.B ≈ [4.415675759647131
 48.334204475215365]

 sysi = innovation_form(sys, R2 = 2I)
 @test sysi.B ≈ [4.225661436353894
 44.52445850991302]

 sysi = innovation_form(sys, R1 = 2I)
 @test sysi.B ≈ [4.734159731874057
 54.719744515739514]

 sysi = ControlSystemsBase.innovation_form(sys, R1=2I, R2=2I)
 @test sysi.B ≈ [4.415675759647131
 48.334204475215365]

# Test with noise filters
sysw = ss([0.5 0.1; 0 0.5], [0,1], eye_(2), 0, 1)
sysi = ControlSystemsBase.innovation_form(sys, sysw=sysw)
@test sysi.A ≈ sys.A
@test sysi.B ≈ [4.01361818808572
 40.26132476965486]


# Test observer_predictor
sysp = ControlSystemsBase.observer_predictor(sys, I(2), I(1))
K = kalman(sys, I(2), I(1))
@test sysp.A == sys.A-K*sys.C
@test sysp.B == [sys.B-K*sys.D K]

@test sysp == observer_filter(sys, K) # Equivalent for continuous-time systems

# test longer prediction horizons

# With K=0, y should have no influence
sys = ssrand(1,1,2, Ts=1)
u = randn(1,5)
K = zeros(2,1)
sysp = observer_predictor(sys, K; h=2)

# test with two different random outputs
@test lsim(sysp, [u; randn(1,5)]).y == lsim(sysp, [u; randn(1,5)]).y

# test that it's the same as simulating the system by itself
@test lsim(sysp, [u; randn(1,5)]).y == lsim(sys, u).y


# With K != 0 but u = 0
K = randn(2,1)
h = 3
sysp = observer_predictor(sys, K; h)
u = zeros(1, 5)
y = zeros(1, 5)
y[1] = 1

yh = lsim(sysp, [u; y]).y

# The first h outputs are all zero
@test maximum(abs, yh[1:h]) < 1e-12
@test abs(yh[h+1]) > eps()

##
A = [
    -0.6437   -0.5055   -0.3211  -0.03438
    -0.165    0.7435   -0.4341   -0.2137
    -0.07843    0.1487    0.4797   -0.7199
    0.5509   -0.3798    -0.175   -0.4614]

B = [
    -0.001511   -0.03363
    0.01829   -0.01114
    -0.03234   -0.01333
    0.01556    -0.0131]

C = [-33.01   32.88   23.15  -5.471]

D = [0   0]

K = [
    -0.005343
    0.003431
    0.0139
    0.008578;;]

sys = ss(A,B,C,D,1)
sysp = observer_predictor(sys, K; h=3)
u = [0.7378277077784556 -0.9823648579212658 0.16545080647905613 -0.04218269410737019 2.0392261068878264 1.1557293975007483 -0.38811443803683415 2.0733577162855688 -0.03625300688766673 -0.12317844047992449; 0.14799957126508187 0.4859599561753988 -1.07200839703822 -0.8326580050678177 0.24617707129291685 0.6912641690407068 0.3761998517214711 -1.604656172130068 -0.747064482343228 -0.974687925632395]
y = [-0.842859151936594 -0.19786693123277427 0.6436197988164484 0.053887981499727844 1.141282640261743 -0.9797169106947525 -0.19891450532826468 1.2050598007441486 0.9346495338941443 0.48283808371749715]

res = lsim(sysp, [u; y])
@test res.y ≈ [0.0 -0.05966333850248531 0.503489609536266 -0.20592242042526876 0.5894787365287978 -0.6386410889293671 0.45779714753135586 2.278268660780028 2.4541372811479922 4.849094227405488]



# Test observer_controller
sys = ssrand(2,3,4)
Q1 = I(4)
Q2 = I(3)
R1 = I(4)
R2 = I(2)
@test are(sys, Q1, Q2) == are(Continuous, sys.A, sys.B, Q1, Q2)
@test lyap(sys, Q1) == lyap(Continuous, sys.A, Q1)
L = lqr(sys, Q1, Q2)
K = kalman(sys, R1, R2)
cont = observer_controller(sys, L, K)
@test iszero(cont.D)
syscl = feedback(sys, cont)

pcl = poles(syscl)
A,B,C,D = ssdata(sys)
allpoles = [
    eigvals(A-B*L)
    eigvals(A-K*C)
]
@test sort(pcl, by=LinearAlgebra.eigsortby) ≈ sort(allpoles, by=LinearAlgebra.eigsortby) 
@test cont.B == K

## Test time scaling
for balanced in [true, false]
    sys = ssrand(1,1,5);
    t = 0:0.1:50
    a = 10

    Gs = tf(1, [1e-6, 1]) # micro-second time scale modeled in seconds
    Gms = time_scale(Gs, 1e-6; balanced) # Change to micro-second time scale
    @test Gms == tf(1, [1, 1])
end



# Test observer_controller discrete with LQG
Ts = 0.01
sys = ssrand(2,3,4; Ts, proper=true)
Q1 = I(4)
Q2 = I(3)
R1 = I(4)
R2 = I(2)
@test are(sys, Q1, Q2) == are(Discrete, sys.A, sys.B, Q1, Q2)
@test lyap(sys, Q1) == lyap(Discrete, sys.A, Q1)
L = lqr(sys, Q1, Q2)
K = kalman(sys, R1, R2; direct = true)
cont = observer_controller(sys, L, K, direct=true)
@test !iszero(cont.D)
syscl = feedback(sys, cont)
@test isstable(syscl)

# Test observer_controller discrete with pole placement
Ts = 0.01
sys = ssrand(2,3,4; Ts, proper=true)
p = exp.(Ts .* [-10, -20, -30, -40])
p2 = exp.(2*Ts .* [-10, -20, -30, -40])
L = place(sys, p, :c)
K = place(sys, p2, :o)
cont = observer_controller(sys, L, K)
@test iszero(cont.D)
syscl = feedback(sys, cont)

pcl = poles(syscl)
A,B,C,D = ssdata(sys)
allpoles = [
    eigvals(A-B*L)
    eigvals(A-K*C)
]
@test sort(pcl, by=real) ≈ (sort(allpoles, by=real)) rtol=1e-3
@test cont.B == K


Kd = place(sys, p2, :o; direct = true) 
@test Kd == place(sys.A', (sys.C*sys.A)', p2)'
cont_direct = observer_controller(sys, L, Kd, direct=true)
@test !iszero(cont_direct.D)

syscld = feedback(sys, cont_direct)
@test isstable(syscld)

pcl = poles(syscld)
A,B,C,D = ssdata(sys)
allpoles = [
    p; p2
]
@test sort(pcl, by=real) ≈ sort(allpoles, by=real) rtol=1e-3

## Test time scaling
for balanced in [true, false]
    sys = ssrand(1,1,5);
    t = 0:0.1:50
    a = 10

    Gs = tf(1, [1e-6, 1]) # micro-second time scale modeled in seconds
    Gms = time_scale(Gs, 1e-6; balanced) # Change to micro-second time scale
    @test Gms == tf(1, [1, 1])
end



## Test balancing with Duals
using ForwardDiff: Dual
A = Dual.([-0.21 0.2; 0.2 -0.21])
B = Dual.(0.01*[1 0; 0 1])
C = Dual.([1 0; 0 1])
D = Dual.(0)
sys = ss(A,B,C,D)

sysb,T = ControlSystemsBase.balance_statespace(sys)
@test T != I
@test similarity_transform(sysb, T) ≈ sys


# controllability

sys = ssrand(1,1,2,proper=true)
sys = [sys; 2sys] # 1 uncontrollable mode

res = controllability(sys)
@test !res.iscontrollable
@test all(==(3), res.ranks)
@test all(<(sqrt(eps())), res.sigma_min)


sys = [sys; 2sys] # 3 uncontrollable modes
res = controllability(sys)
@test !res.iscontrollable
@test all(==(5), res.ranks) # Three uncontrollable modes 8 - 3 = 5
@test all(<(sqrt(eps())), res.sigma_min)



sys = ssrand(1,1,2,proper=true)
sys = [sys 2sys]

res = observability(sys)
@test !res.isobservable
@test all(==(3), res.ranks)
@test all(<(sqrt(eps())), res.sigma_min)

# stabilizability and detectability
A = [-1.0 0; 0 2]
B = [0.0; 1;;]
res = controllability(A, B)
@test !res.iscontrollable
@test res.isstabilizable
@test length(res.poles) == 2
@test res.ranks[findfirst(≈(-1), real.(res.poles))] == 1
@test !controllability([1.0 0; 0 -2], B).isstabilizable
res = observability(A, B')
@test !res.isobservable
@test res.isdetectable
@test !observability([1.0 0; 0 -2], B').isdetectable

# The stability region depends on the time evolution
A = [0.5 0; 0 -2] # The uncontrollable mode is unstable in continuous time and stable in discrete time
@test !controllability(Continuous, A, B).isstabilizable
@test controllability(Discrete, A, B).isstabilizable
@test controllability(ss(A, B, [1 1], 0, 0.1)).isstabilizable
@test !controllability(ss(A, B, [1 1], 0)).isstabilizable
@test observability(Discrete, A, B').isdetectable
@test observability(ss(A, B, B', 0, 0.1)).isdetectable
@test !observability(ss(A, B, B', 0)).isdetectable

# Uncontrollable modes on the stability boundary
A = [0.0 0; 0 -1]
res = controllability(A, [0.0; 1;;])
@test !res.isstabilizable
@test res.poles[findfirst(iszero, res.poles)] === 0.0
@test !controllability(Discrete, [1.0 0; 0 0.5], [0.0; 1;;]).isstabilizable
@test !controllability([0 1.0 0; -1 0 0; 0 0 -1], [0.0; 0; 1;;]).isstabilizable # Uncontrollable undamped oscillation
@test controllability([0 1.0 0; -1 0 0; 0 0 -1], [0.0; 1; 0;;]).isstabilizable

# Uncontrollable repeated eigenvalues
for λ in (0.0, -1.0, 2.0)
    A = [λ 1 0; 0 λ 0; 0 0 -3]
    B = [0.0; 0; 1;;]
    res = controllability(A, B)
    @test !res.iscontrollable
    @test res.isstabilizable == (λ < 0)
    @test count(==(λ), res.poles) == 2
    res = observability(A', B')
    @test !res.isobservable
    @test res.isdetectable == (λ < 0)
end
# A controllable Jordan block of size two and an uncontrollable simple eigenvalue at the same
# location, in non-modal coordinates. The computed eigenvalues of the Jordan block are perturbed by
# about √ϵ, and depending on the coordinates, so is the computed simple eigenvalue. The rank
# condition at the computed eigenvalues may then be met for the default tolerance.
for seed in 1:5, λ in (0.0, -1.0, 1.0)
    T = randn(MersenneTwister(seed), 4, 4)
    A = T*[λ 1 0 0; 0 λ 0 0; 0 0 λ 0; 0 0 0 -2]/T
    res = controllability(A, T*[0.0; 1; 0; 1;;])
    @test !res.iscontrollable
    @test res.isstabilizable == (λ < 0)
    @test count(≈(λ, atol=1e-6), res.poles) == 3
    res = observability(A', (T*[0.0; 1; 0; 1;;])')
    @test !res.isobservable
    @test res.isdetectable == (λ < 0)
    A = T*[λ 1 0 0; 0 λ 0 0; 0 0 -3 0; 0 0 0 -2]/T # A single Jordan block
    @test controllability(A, T*[0.0; 1; 1; 1;;]).iscontrollable
    @test !controllability(A, T*[1.0; 0; 1; 1;;]).iscontrollable
    @test controllability(A, T*[1.0; 0; 1; 1;;]).isstabilizable == (λ < 0)
end
let # A double complex eigenvalue in a Jordan block that is not controllable
    J = [0 1.0; -1 0]
    A = [J I(2) zeros(2); zeros(2, 2) J zeros(2); zeros(1, 4) -1]
    B = [zeros(4); 1;;]
    res = controllability(A, B)
    @test !res.iscontrollable
    @test !res.isstabilizable
    res = controllability(A - 0.1I, B)
    @test !res.iscontrollable
    @test res.isstabilizable
end
@test controllability(zeros(0, 0), zeros(0, 1)).isstabilizable
# Distinct eigenvalues that are merged into a cluster or located in the origin up to the tolerance
# of `count_eigval_multiplicity`. The rank condition is not met at the exactly computed eigenvalue.
for A in (diagm([3e-8, -1e-8, -1.0]), diagm([2.0, 2+1e-7, -1.0]), diagm([1e-8, -1e-8, -1.0]))
    res = controllability(A, [0.0; 1; 1;;])
    @test !res.iscontrollable
    @test !res.isstabilizable
    @test !observability(A, [0.0 1 1]).isobservable
    @test !observability(A, [0.0 1 1]).isdetectable
    @test controllability(A, [1.0; 1; 1;;]).iscontrollable
end
res = controllability(diagm([1e-11, -1e4]), [0.0; 1;;])
@test !res.iscontrollable
@test !res.isstabilizable


## https://github.com/JuliaControl/ControlSystems.jl/issues/1014
P_test = zpk(
[-101.47795511977208 + 0.0im
    -48.91219110762173 + 0.0im
    -7.282563985219324 + 7.114985406231401im
    -7.282563985219324 - 7.114985406231401im
    -7.96322290641594 + 0.0im
    -1.5268748507837735 + 1.2594070637611725im
    -1.5268748507837735 - 1.2594070637611725im
    -0.7114937019357614 + 0.0im
],
[ -101.32273797977184 + 0.0im
 -49.510558929948274 + 0.0im
               -20.0 + 0.0im
  -11.82446898287247 + 0.0im
 -10.604444850836952 + 0.0im
  -5.297845964509693 + 6.146324852257861im
  -5.297845964509693 - 6.146324852257861im
 -1.4795349979133343 + 1.2376578249023653im
 -1.4795349979133343 - 1.2376578249023653im
 -0.6235091399063754 + 0.0im
 -0.2743617810110765 + 0.0im
],
704.6392766532747
);

C_test = zpk(
    [-0.5 + 0.0im],
    [0.],
    0.6
);

S_test = sensitivity(P_test, C_test);
n,w = hinfnorm(S_test)
@test n ≈ 1.3056118418593037 atol=1e-3
# The gain peak is flat, so the peak frequency is only determined to within ~w*√tol
@test w ≈ 5.687023116875403 atol=1e-2
n,w = hinfnorm(S_test, tol=1e-10)
@test n ≈ 1.3056118418593037 atol=1e-3
@test w ≈ 5.687023116875403 atol=1e-3
end

