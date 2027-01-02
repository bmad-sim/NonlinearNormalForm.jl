using NonlinearNormalForm
using NonlinearNormalForm: NonlinearNormalForm as NNF
using TPSAInterface
using TPSAInterface: TPSAInterface as TI
using Test, GTPSA

include("readfpp.jl")
include("wrapped_tpsa.jl")

@testset "Composition and inversion" begin
    # The inverse of a small matrix is the same as inv, also of triangular ones
    A = [2.0 1.0 0.5 0.0; -0.3 1.5 0.2 0.1; 0.4 0.0 1.2 -0.7; 0.1 0.3 -0.2 0.9]
    for B in (A, [i <= j ? A[i,j] : 0.0 for i in 1:4, j in 1:4], [i == j ? A[i,j] : 0.0 for i in 1:4, j in 1:4], A .+ 0.1im .* A')
        @test NNF.matinv(B) ≈ inv(B)
    end
    d = Descriptor(1, 2; np=1, po=2, ko=2, to=2) 
    x1 = vars(d)[1]
    m1 = DAMap(v=[1+2*x1+2*x1^2], v0=[4])
    m2 = DAMap(v=[1+2*x1+2*x1^2], v0=[3])
    # the keyword init is the previous name of tpsa
    @test DAMap(m1; init=d).v == DAMap(m1; tpsa=d).v == m1.v
    @test DAMap(init=d, nv=1, np=1, v=[x1]).v == DAMap(tpsa=d, nv=1, np=1, v=[x1]).v
    # (from a matrix of numbers the TPSA cannot be inferred: init is its only source)
    @test DAMap(init=d, nv=1, np=1, v_matrix=[2.0;;]).v == DAMap(tpsa=d, nv=1, np=1, v_matrix=[2.0;;]).v
    @test VectorField(init=d, v=[x1]).v == VectorField(tpsa=d, v=[x1]).v
    @test VectorField(VectorField(v=[x1]); init=d).v == VectorField(VectorField(v=[x1]); tpsa=d).v

    mt1 = TPSAMap(m1)
    mt2 = TPSAMap(m2)
    
    tol = 1e-10

    @test norm(m2∘m1 - DAMap(v=[1+4*x1+12*x1^2], v0=[4])) < tol
    @test norm(mt2∘mt1 - TPSAMap(v=[5-12*x1-4*x1^2], v0=[4])) < tol
    @test norm(m2^2 - m2∘m2) < tol
    @test norm(mt2^2 - mt2∘mt2) < tol
    @test norm(m2^3 - m2∘m2∘m2) < tol
    @test norm(mt2^3 - mt2∘mt2∘mt2) < tol
    @test norm(m2^3 - DAMap(v=[1+8*x1+56*x1^2], v0=[3])) < tol
    @test norm(mt2^3 - TPSAMap(v=[13+8*x1-8*x1^2], v0=[3])) < tol

    @test norm(m1^-2 - inv(m1^2)) < tol
    @test norm(m1^-3 - DAMap(v=[4+0.125*x1-0.109375*x1^2],v0=[1])) < tol
    @test norm(m1^-3 - inv(m1^3)) < tol
    @test norm(mt1^-2 - inv(mt1^2)) < tol
    @test norm(mt1^-3 - inv(mt1^3)) < tol
    @test norm(mt1^-3 - TPSAMap(v=[4+0.9615384615384616E-02*x1-0.4978379608557124E-04*x1^2],v0=[-35])) < tol 
end

@testset "Constructors" begin
    d = Descriptor(4, 2)
    dc = Descriptor(6, 2)
    x = vars(d)
    z = vars(dc)
    R = [0.6 0.8; -0.8 0.6]
    M = [R zeros(2,2); 0.1*R R]
    # the number of variables from each input alone (nv given: the control)
    m = DAMap(tpsa=d, nv=4, v_matrix=M)
    @test norm(DAMap(tpsa=d, v_matrix=M) - m) == 0
    @test jacobian(m) == M
    @test length(DAMap(tpsa=d, v0=ones(4)).v0) == 4
    @test DAMap(tpsa=d, s=M).s == M
    @test length(DAMap(tpsa=dc).v0) == 6
    # coasting: the last row of v or v_matrix is the energy-like variable, a parameter
    Mc = [M zeros(4,2); 0 0 0 0 1 0.5; 0 0 0 0 0 1]
    vc = [sum(Mc[i,j]*z[j] for j in 1:6) for i in 1:6]
    for mc in (DAMap(tpsa=dc, v_matrix=Mc), DAMap(v=vc), DAMap(v=vc, v0=zeros(5)))
      @test length(mc.v0) == 5 && NNF.iscoasting(mc)
      @test norm(mc.v - vc) == 0
    end
    F = VectorField(v=[sum(M[i,j]*x[j] for j in 1:4) for i in 1:4])
    @test norm(VectorField(tpsa=d, v_matrix=M) - F) == 0
    f = Quaternion(0*x[1], x[1], x[2], 0*x[1])
    @test length(VectorField(nv=4, q=f).v) == 4
    @test_throws "Number of variables" VectorField(q=f) # (6 variables by default, as the maps)

    # checksymp of a map and of a matrix, for a matrix that is not symplectic
    A = [1.0 2 0 1; 0 1 3 0; 2 0 1 0; 0 1 0 1]
    J = [0 1 0 0; -1 0 0 0; 0 0 0 1; 0 0 -1 0]
    @test norm(TI.scalar.(checksymp(DAMap(tpsa=d, nv=4, v_matrix=A))) - (A*J*A' - J)) < 1e-14
    @test norm(checksymp(A) - (A'*J*A - J)) < 1e-14
    @test norm(checksymp(A) - (A*J*A' - J)) > 1

    @test all(n->isdefined(NNF, n), names(NNF))
    @test_throws "orbital ray type" NNF.add!(zero(F), F, VectorField(v=complex.(F.v)))
end

@testset "Vector fields" begin
    d = Descriptor(4, 3; np=1, po=2, ko=2, to=3)
    x = vars(d)
    k = TI.mono(d, 5)
    tol = 1e-12
    # (without linear parts and scalars, the operators below are exact in the truncated algebra)
    F = VectorField(v=[0.1*x[1]*x[2], 0.2*x[3]^2, -0.1*x[4]*k, 0.3*x[1]*x[4]], 
                    q=Quaternion(0*x[1], 0.2*x[1]*x[3], 0.1*k*x[2], -0.3*x[4]^2))
    H = VectorField(v=[0.2*x[3]*k, 0.1*x[1]^2, 0.1*x[2]*x[4], -0.2*x[3]*x[2]], 
                    q=Quaternion(0*x[1], -0.1*x[2]*k, 0.2*x[4]*x[1], 0.1*x[3]^2))
    m = DAMap(v=[x[1]+x[2]^2, x[2], x[3]+k*x[1], x[4]-x[3]^2], nv=4, np=1, 
              q=Quaternion(1+x[1], 0.2*x[2], x[3]^2, 0.1*k))

    @test norm(copy(F)) == norm(F) && norm(copy(F)-F) == 0
    @test norm(VectorField(F; tpsa=d) - F) == 0

    # exp and log are inverse, with spin (also a spin rotation to 0th order)
    Fs = copy(F)
    Fs.q.q2[0] = 0.3
    for G in (F, Fs)
      @test norm(log(exp(G, one(m))) - G) < tol
      @test norm(exp(log(complex(exp(G, m))), one(complex(m))) - complex(exp(G, m))) < tol
    end
    @test norm(exp(F, m) - (m + F*m + F*(F*m)/2 + F*(F*(F*m))/6)) < tol
    # also with a large rotation of the spin by θ on the orbit (log did not converge near θ = π, and near 2π)
    Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do # (exp: slow convergence)
      for θ in (1.0, 2.9, 3.14, 4.5, 5.5, 6.1, 6.2)
        w = θ/2 .* (0.3, 0.8, 0.5)./norm((0.3, 0.8, 0.5))
        G = VectorField(v=F.v, q=Quaternion(0*x[1], w[1] + 0.1*x[1] + 0.05*k, w[2] + 0.2*x[3], w[3] + 0.1*x[2]*k))
        # (near 2π rounding errors grow, at order 3 as (2π - θ)^-3)
        @test norm(log(exp(G, one(m))) - G) < (θ < 6 ? tol : 100*tol)
        # in few iterations (a wrong update still converges to the same log, but slowly)
        L = zero(G)
        NNF.log!(L, exp(G, one(m)); nmax=3)
        @test norm(L - G) < (θ < 6 ? tol : 100*tol)
        # the first guess of the spin part is the logarithm of the quaternion
        q = exp(G.q)
        h = NNF._log_quaternion_factor(q)
        @test norm(VectorField(v=0*F.v, q=Quaternion(0*h, h*q.q1, h*q.q2, h*q.q3) - G.q)) < (θ < 6 ? tol : 100*tol)
      end
    end
    # not defined for a rotation by 2π, up to rounding errors and exactly
    for ε in (1e-9, 0)
      @test_throws "angle 2π" NNF._log_quaternion_factor(Quaternion(-1 + 0*x[1], 0*x[1], ε + 0*x[1], 0*x[1]))
    end

    # [F,H] as operators
    @test norm(NNF.lb(F, H)*m - (F*(H*m) - H*(F*m))) < tol
    @test norm(NNF.lb(F, H)*m) > 1e-3
    # with scalars in the spin parts the commutator of the quaternions is in it (above it is of
    # order 4, truncated): h f - f h = 0.2*0.3*(x̂ŷ - ŷx̂) = 0.12 ẑ on the orbit
    Hs = copy(H)
    Hs.q.q1[0] = 0.2
    @test norm(NNF.lb(Fs, Hs)*m - (Fs*(Hs*m) - Hs*(Fs*m))) < tol
    @test TI.scalar(NNF.lb(Fs, Hs).q.q3) ≈ 0.12
    @test norm(+m - m) == 0 && norm(+F - F) == 0

    # Real and complex arguments
    @test norm(F*complex(m) - complex(F*m)) < tol
    @test norm(exp(F, complex(m)) - complex(exp(F, m))) < tol

    # Quaternions of TPSs (with @FastTPSA) against the products of the units: i*j = k, j*k = i, k*i = j, i*i = -1
    q1 = Quaternion(1 + x[1], 0.2 + x[2], 0.3 + x[3]*k, -0.4 + x[4])
    q2 = Quaternion(0.5 + x[3], -0.2 + x[1]^2, 0.7 + x[2], 0.1 + k)
    same(a, b) = all(i->TI.norm_tps(a[i]-b[i]) < tol, 1:4)
    units = ((1, 1), (1, 2), (1, 3), (1, 4)), ((1, 2), (-1, 1), (1, 4), (-1, 3)), ((1, 3), (-1, 4), (-1, 1), (1, 2)),
            ((1, 4), (1, 3), (-1, 2), (-1, 1)) # (sign, component) of the product of the units i and j
    p = [zero(k) for _ in 1:4]
    for i in 1:4, j in 1:4
      sgn, c = units[i][j]
      p[c] += sgn*(q1[i]*q2[j])
    end
    q = zero(q1)
    NNF.mul!(q, q1, q2)
    @test same(q, p) && same(q1*q2, p)
    NNF.inv!(q, q1)
    @test same(q*q1, one(q1)) && same(q1*q, one(q1)) && same(q, inv(q1))
    @test TI.norm_tps(norm(q1)^2 - sum(c->c^2, q1)) < tol
    # zero and one in the TPSA of the quaternion, not the current Descriptor
    Descriptor(1, 1)
    z, o = zero(q1), one(q1)
    @test all(i->TI.getinit(z[i]) == TI.getinit(o[i]) == TI.getinit(q1[i]), 1:4)
    @test all(iszero, z) && isone(o.q0) && all(iszero, (o.q1, o.q2, o.q3))
    # show: the components as the TPSA package shows a vector of TPSs, without calling it a vector
    head = string(typeof(q1), " (q0, q1, q2, q3):\n")
    for sh in (q -> sprint(show, MIME"text/plain"(), q), q -> sprint(show, q))
      @test sh(q1) == head*split(sh(collect(q1)), '\n'; limit=2)[2]
      @test !occursin("Vector", sh(q1)) && occursin("Descriptor", sh(q1))
    end

    # Quaternions of numbers: a rotation by π/2 around y turns z to x. Mixed number types are promoted
    qy = Quaternion(cos(pi/4), 0, sin(pi/4), 0)
    @test qy isa Quaternion{Float64} && collect(qy*Quaternion(0, 0, 0, 1)*inv(qy)) ≈ [0, 1, 0, 0]
    @test exp(Quaternion(0, 0, pi/4, 0)) ≈ qy && inv(qy)*qy ≈ one(qy) && norm(qy) ≈ 1
    @test 2*qy == qy + qy == qy/0.5 && qy - qy == zero(qy) == -zero(qy) && qy*one(qy) == qy == Quaternion(collect(qy))
    @test hash(qy) == hash(Quaternion(collect(qy)))
    @test (2 .* qy) isa Vector{Float64} && NNF.vect(qy) == [0, sin(pi/4), 0]

    q_map = [0 1 0 0; 1 0 0 2; 0 0 3 0; 0 0 0 0]
    @test [DAMap(tpsa=d, nv=4, v=x, q_map=q_map).q[i][j] for i in 1:4, j in 1:4] == q_map
end

@testset "Operators: * scales, ∘ composes" begin
    d = Descriptor(2, 3; np=1, po=1)
    z = [TI.mono(d, i) for i in 1:3]
    m = DAMap(v=[z[1] + z[2]^2 + z[3]*z[1], z[2] + 0.5*z[1]^2], nv=2, v0=[0.1, 0.2])
    n = DAMap(v=[z[1] - 0.3*z[2]^2, z[2] + z[1]*z[2]], nv=2)
    same(a, b) = all(TI.norm_tps.(a[1:2] .- b[1:2]) .< 1e-15)  # (the variables, not the parameter)
    for s in (2, -1.5, 1 + 2im, z[1], complex(z[2]))
      @test same((s*m).v, s .* m.v) && same((m*s).v, m.v .* s) && (s*m).v0 == m.v0
    end
    @test same((-m).v, -m.v) && same((m/2).v, m.v ./ 2)
    @test same(((2I)*m).v, 2 .* m.v) && same((m*(2I)).v, 2 .* m.v) && same((m/(2I)).v, m.v ./ 2) && same(((2I)\m).v, m.v ./ 2)
    @test same((m ∘ I).v, m.v) && same((I ∘ m).v, m.v)
    # composition only with ∘ (also of a TPS with a map), powers and inverse are those of ∘
    @test TI.norm_tps((z[1] + z[2]^2) ∘ m - (m.v[1] + m.v[2]^2)) < 1e-15
    @test same((m^2).v, (m ∘ m).v) && same((n^-1 ∘ n).v, one(n).v)
    @test_throws MethodError m*n
    @test_throws MethodError m/n
    @test_throws MethodError m\n
    @test isempty(Test.detect_ambiguities(NonlinearNormalForm))
end

@testset "Self-consistency of normal and factorise" begin
  # A rotation (tunes 0.29, 0.37, 0.202, away from resonances up to order 7) and a nonlinear kick with
  # parameters δ, k (and dispersion), also with a coasting plane (t, conjugate to δ), a third plane, 
  # spin or damping
  function testmap(d, nv; spin=false, damping=false, dispersion=true)
    z = [TI.mono(d, i) for i in 1:TI.ndiffs(d)]
    x, px, y, py = z[1:4]
    δ, k = TI.ndiffs(d) > nv ? z[nv+1:nv+2] : (0, 0)
    r(q, a, b) = (cospi(2q)*a + sinpi(2q)*b, cospi(2q)*b - sinpi(2q)*a)
    rot = [r(0.29, x, px)..., r(0.37, y, py)...]
    H = 0.1*x^3 - 0.2*x*y^2 + 0.05*x*y*(1+k) + 0.1*(k+δ)*x^2 + 0.2*(k-δ)*y^2 + 0.03*px*y + 0.1*x^4 +
        0.04*x^3*δ + dispersion*(0.1*x*δ + 0.05*y*δ^2 + 0.02*x*δ*k)
    nv == 6 && (H += 0.03*x*z[5] + 0.1*(1+k)*y*z[5]^2 + 0.05*z[5]^3 + 0.1*k*z[5]^2)
    F = [-TI.deriv(H, 2), TI.deriv(H, 1), -TI.deriv(H, 4), TI.deriv(H, 3)]
    if nv == 5
      push!(rot, z[5] + 0.1*δ + 0.05*δ^2)
      push!(F, -TI.deriv(H, 6))
    elseif nv == 6
      append!(rot, r(0.202, z[5], z[6]))
      append!(F, (-TI.deriv(H, 6), TI.deriv(H, 5)))
    end
    m = exp(VectorField(v=F), DAMap(v=rot, nv=nv))
    if damping
      v = [(0.98-0.01*k)*x, 0.95*px+0.01*px*x^2, (0.97+0.02*k)*y, 0.96*py]
      nv == 6 && append!(v, (0.985*z[5], (0.965+0.01*k)*z[6]))
      m = DAMap(v=v, nv=nv) ∘ m
    end
    spin || return m
    # (spin tune 0.275, 0.015 away from the spin-orbit resonances up to order 6)
    n = (0.21+0.2*x+0.1*δ, 0.43+0.3*y+0.1*k+0.1*x^2, 1.07+0.1*px)
    s = 1/sqrt(1 + n[1]^2 + n[2]^2 + n[3]^2)
    return DAMap(v=m.v[1:nv], q=[s, s*n[1], s*n[2], s*n[3]], nv=nv)
  end
  # A map that commutes with the normal form: the exponential of the vector field of H(J, k, δ) in
  # the normalised coordinates, with spin and a rotation of the spin around y by φ(J, k, δ); H and φ
  # depend on nothing (0), the parameters (1), also the amplitudes (2)
  function commuting(m, dependence)
    nv = NNF.nvars(m)
    init = TI.getinit(m)
    z = [TI.mono(init, i) for i in 1:TI.ndiffs(init)]
    δ, k = TI.ndiffs(init) > nv ? z[nv+1:nv+2] : (0, 0)
    J1, J2 = (z[1]^2 + z[2]^2)/2, (z[3]^2 + z[4]^2)/2
    h1, h2 = 0.3 + (dependence > 0)*(0.2*δ - 0.1*k + 0.3*δ^2), -0.2 + (dependence > 0)*0.1*δ*k
    # The derivatives H₁, H₂ (H₃) of H with respect to the amplitudes, written out (H itself has terms
    # of higher orders, which the TPSA may not have)
    H1 = h1 + (dependence > 1)*(J1 - 0.4*J2*(1+δ))
    H2 = h2 + (dependence > 1)*(0.9*J2^2 - 0.4*J1*(1+δ))
    if nv == 6
      J3 = (z[5]^2 + z[6]^2)/2
      H1 -= (dependence > 1)*0.2*J3
      H3 = 0.4 + 0*J3 + (dependence > 0)*0.2*k + (dependence > 1)*(0.6*J3 - 0.2*J1)
    end
    F = [-H1*z[2], H1*z[1], -H2*z[4], H2*z[3]]
    nv == 5 && push!(F, -TI.deriv(h1 + 0*J1, 6)*J1 - TI.deriv(h2 + 0*J1, 6)*J2 + (dependence > 1)*0.4*J1*J2) # -∂H/∂δ
    nv == 6 && append!(F, (-H3*z[6], H3*z[5]))
    C = exp(VectorField(v=F), DAMap(v=z[1:nv], nv=nv))
    isnothing(m.q) && return C
    φ = 0.3 + 0*J1 + (dependence > 0)*(0.2*δ - 0.3*k*δ) + (dependence > 1)*(0.4*J1 - 0.3*J2*(1+δ) + 0.5*J1*J2)
    return DAMap(v=C.v[1:nv], q=[cos(φ), zero(φ), sin(φ), zero(φ)], nv=nv)
  end
  # Only the terms up to the total order T are right (see the truncations below): all measures are
  # on those. The sum of the absolute values of the coefficients of the monomials with bad(mono)
  trust(t, T) = T < TI.totalord(t) ? TI.cutord(t, T+1) : t
  offending(t, bad, T) = (s = 0.0; TI.foreach_term((mono, v) -> bad(Int.(mono)) && (s += abs(v)), trust(t, T)); s)
  nrm(t, T) = TI.norm_tps(trust(t, T))
  # The canonical spin part: on the orbit (the variables at 0) q₂ = 0, for the parameters at 0
  # (canonise = 0) or all (1); for 2 q₂ has in phasors no terms of J and the parameters
  function spinterms(a, canonise, nv, nhv, T)
    canonise == 0 && return abs(TI.scalar(a.q.q2))
    canonise == 1 && return offending(a.q.q2, o -> all(==(0), o[1:nv]), T)
    return offending((a ∘ c_map(a)).q.q2, o -> NNF.is_tune_shift(1, o, nhv, true) && (nv == nhv || o[nv] == 0), T)
  end
  # In phasors, the normal form R and the maps r that commute with it have in the component j only
  # zⱼ f(J, parameters) (rotations and dilations), for a coasting beam t + f(J, parameters) in t
  function shape(R, nv, nhv, T)
    s = sum(j -> offending(R.v[j], o -> !NNF.is_tune_shift(j, o, nhv) || (nv > nhv && o[nv] != 0), T), 1:nhv)
    if nv > nhv
      s += offending(R.v[nv], o -> o[nv] == 1 && sum(o) == 1 ? false : !NNF.is_tune_shift(nv, o, nhv, true) || o[nv] != 0, T)
      s += abs(TI.geti(R.v[nv], nv) - 1)
    end
    return s
  end
  # Only rotations: zⱼ' z̄ⱼ' = zⱼ z̄ⱼ
  zi(t, i) = TI.mono(TI.getinit(t), i)
  rotation(R, nhv, T) = sum(i -> nrm(R.v[2*i-1]*R.v[2*i] - zi(R.v[1], 2*i-1)*zi(R.v[1], 2*i), T), 1:div(nhv, 2))
  # The spin of R: a rotation around y by an angle that depends on J and the parameters
  ampl(t, nhv, T) = offending(t, o -> !NNF.is_tune_shift(1, o, nhv, true), T)
  spinshape(R, nhv, T) = nrm(R.q.q1, T) + nrm(R.q.q3, T) + ampl(R.q.q0, nhv, T) + ampl(R.q.q2, nhv, T)
  # Canonical: the Poisson brackets of the components (products of derivatives: one order less)
  symp(m, T) = norm(nrm.(NNF.checksymp(m), T-1))
  function dif(m1, m2, T; determined_t=false)
    dv = m1.v .- m2.v
    determined_t && (dv[NNF.nvars(m1)] = determined(dv[NNF.nvars(m1)], NNF.nvars(m1), NNF.nhvars(m1)))
    d = norm(nrm.(dv, T))
    isnothing(m1.q) || (d += sum(i -> nrm(m1.q[i] - m2.q[i], T), 1:4))
    return d
  end
  # For a coasting beam, the canonisation leaves the terms xᵢ²p and pxᵢ²p of t undetermined where
  # p δ xᵢ is not in the TPSA (see "Truncation" in factorise), in phasors the terms Jᵢp: t without
  # them
  function determined(t, nv, nhv; phasors=false)
    out = zero(t)
    TI.foreach_term(t) do mono, v
      o = Int.(mono)
      j = phasors ? findfirst(i -> isodd(i) && o[i] == 1 && o[i+1] == 1, 1:nhv) : findfirst(==(2), o[1:nhv])
      und = !isnothing(j) && sum(o[1:nv]) == 2 && # p δ xᵢ, with p the part of the parameters
            !TI.isvalidm(TI.getinit(t), [(i > nv)*o[i] + (i == nv+1 || i == 2*cld(j, 2)-1) for i in eachindex(o)])
      und || TI.setm!(out, v, mono)
    end
    return out
  end
  # The factors: a0 the identity in the variables (for a coasting beam with terms linear in x, px,
  # y, py in t), a1 linear in the variables (t: up to quadratic), a2 the identity to first order
  hord(o, nhv) = sum(o[1:nhv])
  function factors(f, nv, nhv, T)
    s = 0.0
    for j in 1:nv
      coast = j > nhv
      s += offending(f.a0.v[j] - zi(f.a0.v[j], j), o -> hord(o, nhv) > coast || o[nv]*(nv-nhv) > 0, T)
      s += offending(f.a1.v[j] - coast*zi(f.a1.v[j], j), o -> coast ? hord(o, nhv) > 2 || o[nv] > 0 || sum(o) == 0 :
                                                                     hord(o, nhv) != 1 || o[nv]*(nv-nhv) > 0, T)
      s += offending(f.a2.v[j] - zi(f.a2.v[j], j), o -> sum(o[1:nv]) <= 1, T)
    end
    return s
  end

  d = Descriptor(4, 5; np=2, po=5, ko=5, to=5)
  dc = Descriptor(5, 5; np=2, po=5, ko=5, to=5)
  d3 = Descriptor(6, 4; np=2, po=4, ko=4, to=4)
  all_ = typemax(Int) # (all terms right)
  # Other truncations. The parameters are never substituted, so po, ko and to lose no terms. The
  # dispersion, x -> x + η(δ, k) with δ a GTPSA parameter, feeds the terms that vo drops into the
  # total order vo + 1, and the linear coupling those that individual orders `no` of the variables
  # drop into their total order: only the terms up to vo, or the smallest `no`, are right. With δ a
  # GTPSA variable all are (the dropped terms stay dropped)
  dvo = Descriptor(4, 3; np=2, po=2, ko=2, to=5)
  cases = [("4D", testmap(d, 4), all_), ("4D spin", testmap(d, 4; spin=true), all_), ("coasting", testmap(dc, 5), all_),
           ("coasting spin", testmap(dc, 5; spin=true), all_), ("order 7, no parameters", testmap(Descriptor(4, 7), 4), all_),
           ("3 planes spin", testmap(d3, 6; spin=true), all_), ("3 planes, damping spin", testmap(d3, 6; damping=true, spin=true), all_),
           ("damping", testmap(d, 4; damping=true), all_), ("damping spin", testmap(d, 4; damping=true, spin=true), all_),
           ("vo 3 < to 5, no dispersion, spin", testmap(dvo, 4; spin=true, dispersion=false), all_),
           ("vo 3 < to 5, spin", testmap(dvo, 4; spin=true), 3),
           ("vo 3 < to 5, damping spin", testmap(dvo, 4; spin=true, damping=true), 3),
           ("ko 1 < po 2, spin", testmap(Descriptor(4, 5; np=2, po=2, ko=1, to=5), 4; spin=true), all_),
           ("po 1, spin", testmap(Descriptor(4, 4; np=2, po=1, to=4), 4; spin=true), all_),
           ("vo 2 < po 3, spin", testmap(Descriptor(4, 2; np=2, po=3, ko=3, to=4), 4; spin=true), 2),
           ("to 5 < vo + po, ko 2 < po 3, spin", testmap(Descriptor(4, 4; np=2, po=3, ko=2, to=5), 4; spin=true), 4),
           ("individual orders, spin", testmap(Descriptor(4, 5; np=2, po=2, ko=2, to=5, no=[5, 5, 3, 3, 2, 1]), 4; spin=true), 3),
           ("coasting, δ parameter, vo 4 < to 5, spin", testmap(Descriptor(5, 4; np=2, po=2, ko=2, to=5), 5; spin=true), 4),
           ("coasting, δ variable, vo 3 < to 5, spin", testmap(Descriptor(6, 3; np=1, po=2, to=5), 5; spin=true), all_),
           ("coasting, ko 1 < po 2, no dispersion, spin", testmap(Descriptor(5, 5; np=2, po=2, ko=1, to=5), 5; spin=true, dispersion=false), all_)]
  # The orders vo, po, ko, to (and no) systematically, for 4D, damping, and a coasting beam with δ a parameter
  for (vo, po, ko, to, no) in ((3, 3, 3, 3, nothing), (4, 1, 1, 4, nothing), (4, 1, 1, 5, nothing), (3, 2, 1, 3, nothing), 
                               (3, 2, 1, 5, nothing), (3, 2, 2, 4, nothing), (3, 3, 2, 4, nothing), (2, 3, 3, 3, nothing), 
                               (2, 3, 2, 5, nothing), (2, 2, 1, 2, nothing), (3, 2, 2, 5, (3, 3, 3, 3, 2, 1)), 
                               (4, 3, 3, 4, (4, 4, 4, 4, 1, 3)), (4, 2, 2, 5, (3, 3, 4, 4, 2, 2)), (4, 2, 2, 4, (4, 4, 2, 2, 1, 2))),
      (kind, nv, damping) in (("4D", 4, false), ("damping", 4, true), ("coasting", 5, false))
    nos = isnothing(no) ? (;) : (; no=[no[1:4]..., (nv == 5 ? (vo,) : ())..., no[5:6]...])
    vars_no = isnothing(no) ? vo : minimum(no[1:4]) # (terms up to this total order are right with dispersion)
    push!(cases, ("sweep $kind vo $vo po $po ko $ko to $to no $no, spin", 
                  testmap(Descriptor(nv, vo; np=2, po=po, ko=ko, to=to, nos...), nv; spin=true, damping=damping), 
                  to <= vars_no ? all_ : vars_no))
  end
  for (name, m, T) in cases
    nv, nhv = NNF.nvars(m), NNF.nhvars(m)
    damping = occursin("damping", name)
    spin = !isnothing(m.q)
    tol = 1e-10
    a = normal(m)
    c = c_map(m)
    R = inv(c) ∘ inv(a) ∘ m ∘ a ∘ c
    # controls: a normalising map one order too low, and without its spin part
    al = normal(m, min(T, TI.totalord(m)) - 1)
    Rl = inv(c) ∘ inv(al) ∘ m ∘ al ∘ c
    @test shape(R, nv, nhv, T) < tol
    linear = TI.totalord(m) == 2 # (testmap has no nonlinear terms then: no controls that need them)
    @test linear || shape(Rl, nv, nhv, T) > 1e-2
    @test !spin || spinshape(R, nhv, T) < tol
    if spin
      as = DAMap(v=a.v[1:nv], q=[1, 0, 0, 0], nv=nv)
      @test spinshape(inv(c) ∘ inv(as) ∘ m ∘ as ∘ c, nhv, T) > 1e-2
    end
    # without damping only rotations, and a is canonical; with damping neither (control)
    @test (rotation(R, nhv, T) < tol) == !damping
    @test (symp(a, T) < tol) == !damping
    @test symp(m, T) < tol || damping

    for canonise in -1:2
      f = factorise(a; canonise=canonise, damping=damping)
      @test dif(f.a ∘ f.r, a, T) < tol
      @test dif((spin ? f.as ∘ f.a0 : f.a0) ∘ f.a1 ∘ f.a2, f.a, T) < tol
      @test factors(f, nv, nhv, T) < tol
      @test factors((; a0=f.a, a1=f.a, a2=f.a), nv, nhv, T) > 1e-2 # (control)
      # r has the form of the normal form, and the canonised a normalises
      @test shape(inv(c) ∘ f.r ∘ c, nv, nhv, T) < tol
      Ra = inv(c) ∘ inv(f.a) ∘ m ∘ f.a ∘ c
      @test shape(Ra, nv, nhv, T) < tol
      @test !spin || spinshape(Ra, nhv, T) < tol
      if spin && canonise >= 0
        @test spinterms(f.a, canonise, nv, nhv, T) < tol
        @test spinterms(f.a ∘ commuting(m, canonise), canonise, nv, nhv, T) > 1e-2 # (control)
      end
      @test damping || rotation(inv(c) ∘ f.r ∘ c, nhv, T) < tol
      @test damping || all(t -> symp(t, T) < tol, (f.a, f.a0, f.a1, f.a2, f.r))
      # without r the same factors
      f0 = factorise(a; canonise=canonise, damping=damping, compute_r=Val(false))
      @test keys(f0) == filter(!=(:r), keys(f)) && all(k -> dif(f0[k], f[k], T) == 0, keys(f0))
      # the canonised a is the same for any normalising map a ∘ C, C of the freedom that canonise
      # removes (without parameters, 1 is 0), and not for others (control)
      for dependence in 0:2
        canonise >= 0 || break
        err = dif(factorise(a ∘ commuting(m, dependence); canonise=canonise, damping=damping).a, f.a, T)
        same = dependence <= canonise || dependence == 1 && NNF.nparams(m) == 0
        @test same ? err < tol : err > 1e-2
      end
    end

    # One turn: m ∘ a = a ∘ R, the same canonised a, the phases are those of R (TPSs in the phasors),
    # the spin phase the spin tune ν of R, R.q = (cos(πν), 0, -sin(πν), 0)
    f = factorise(a; canonise=2, damping=damping)
    phase1, phase2, phase3 = ([zero(m.v[1]) for _ in 1:div(nhv, 2)+nv-nhv] for _ in 1:3) # (and the slip)
    phase0 = zeros(length(phase1))
    damp0, damp1, damp2 = zeros(div(nhv, 2)), [zero(m.v[1]) for _ in 1:div(nhv, 2)], [zero(m.v[1]) for _ in 1:div(nhv, 2)]
    sphase0, sphase1, sphase2 = [0.0], [zero(m.v[1])], [zero(m.v[1])]
    f1 = factorise(m ∘ f.a; canonise=2, damping=damping, phase=phase2, damp=damp2, spin_phase=spin ? sphase2 : nothing)
    factorise(m ∘ f.a; canonise=1, damping=damping, phase=phase1, damp=damp1, spin_phase=spin ? sphase1 : nothing)
    factorise(m ∘ f.a; canonise=0, damping=damping, phase=phase0, damp=damp0)
    factorise(m ∘ f.a; canonise=2, damping=false, phase=phase3) # (the phases do not depend on the keyword)
    @test dif(f1.a, f.a, T; determined_t=nv > nhv) < tol
    Ra = inv(c) ∘ inv(f.a) ∘ m ∘ f.a ∘ c
    if spin
      nu_R = -atan(Ra.q.q2/Ra.q.q0)/pi
      dnu = complex(sphase2[1]) - nu_R
      @test abs(rem(real(TI.scalar(dnu)), 1, RoundNearest)) < tol
      @test nrm(dnu - TI.scalar(dnu), T) < tol
      @test nrm(sphase1[1] - TI.par(sphase2[1], zeros(Int, nv)), T) < tol
      @test nrm(complex(sphase1[1]) - nu_R - TI.scalar(dnu), T) > 1e-3 # (control)
      factorise(m ∘ f.a; canonise=0, damping=damping, spin_phase=sphase0)
      @test abs(sphase0[1] - TI.scalar(sphase2[1])) < tol
      # n is the conjugation of ŷ with the spin part as, here in the coordinates relative to the
      # orbit, as SciBmad computes it from a (and not in the coordinates of as: control)
      a0 = NNF.factorise_a0(f.a)
      a_isf = inv(a0) ∘ f.a
      yhat = one(f.a)
      NNF.setquat!(yhat.q, q=[0, 0, 1, 0])
      n = (a_isf ∘ yhat ∘ inv(a_isf)).q
      o = zero(f.as.q.q0)
      n_as = f.as.q*Quaternion(o, o, o+1, o)*inv(f.as.q)
      @test sum(i -> nrm(n[i] - n_as[i] ∘ a0, T), 2:4) < tol
      occursin("no dispersion", name) || @test sum(i -> nrm(n[i] - n_as[i], T), 2:4) > 1e-3
    else
      @test_throws ErrorException factorise(a; canonise=1, spin_phase=zero(m.v[1]))
    end
    for i in 1:div(nhv, 2)
      # (phases: from the map divided by a variable, one order less)
      angle_R = angle(TI.divdiff(Ra.v[2*i-1], 2*i-1))/(2*pi)
      dphase = TI.cutdiff(complex(phase2[i]) + angle_R, 2*i-1)
      @test abs(rem(real(TI.scalar(dphase)), 1, RoundNearest)) < tol
      @test nrm(dphase - TI.scalar(dphase), T-1) < tol
      # canonise = 1: the phase at J = 0
      @test nrm(phase1[i] - TI.par(phase2[i], zeros(Int, nv)), T-1) < tol
      @test abs(rem(phase0[i] - TI.scalar(phase2[i]), 1, RoundNearest)) < tol
      @test nrm(phase3[i] - phase2[i], T-1) < tol
      # the damping decrements, the same way
      @test nrm(TI.cutdiff(complex(damp2[i]) + real(log(TI.divdiff(Ra.v[2*i-1], 2*i-1))), 2*i-1), T-1) < tol
      @test nrm(damp1[i] - TI.par(damp2[i], zeros(Int, nv)), T-1) < tol
      @test abs(damp0[i] - TI.scalar(damp2[i])) < tol
      @test (nrm(damp2[i], T-1) > 1e-2) == damping
      T > 2 && !linear && @test nrm(TI.cutdiff(complex(phase1[i]) + angle_R, 2*i-1) - TI.scalar(dphase), T-1) > 1e-3 # (control)
    end
    mu = log.(filter(x->imag(x) > 0, NNF.mat_eigen(NNF.jacobian(m, NNF.HVARS)).values))
    @test sort(cospi.(2 .* TI.scalar.(phase2[1:div(nhv, 2)]))) ≈ sort(cos.(imag.(mu)))
    if nv > nhv
      @test nrm(determined(complex(phase2[end]) - (Ra.v[nv] - zi(Ra.v[nv], nv)), nv, nhv; phasors=true), T) < tol
      @test nrm(phase1[end] - TI.par(phase2[end], zeros(Int, nv)), T) < tol
    end
  end
end

@testset "Orders of the phases, against FPP" begin
  # One turn with two coupled planes, spin, dispersion and a parameter δ, 4D or coasting (nv = 5). Only
  # rotations and kicks: the map of the order o is the truncation of the same map
  function onemap(o, nv, alpha=0.0)
    d = Descriptor(nv, o; np=1, po=o, ko=o, to=o)
    z = [TI.mono(d, i) for i in 1:nv+1]
    x, px, y, py = z[1:4]
    δ = z[nv+1]
    r(q, a, b) = (cospi(2q)*a + sinpi(2q)*b, cospi(2q)*b - sinpi(2q)*a)
    kick = [x, px - 0.3*x^2 + 0.2*y^2 - 0.1*x*δ + 0.1*δ - 0.05*y - 0.4*x^3, y, py + 0.4*x*y + 0.15*y*δ - 0.05*x + 0.02*δ^2]
    rot = [(exp(-alpha) .* r(0.29, x, px))..., (exp(-0.7*alpha) .* r(0.37, y, py))...]
    damp = [x, px*exp(-2*alpha*x^2), y, py]
    if nv == 5
      push!(kick, z[5] - 0.1*x + 0.05*x^2 - 0.075*y^2 - 0.04*y*δ)
      push!(rot, z[5] + 0.1*δ + 0.05*δ^2)
      push!(damp, z[5])
    end
    n = (0.21 + 0.2*x + 0.1*δ, 0.43 + 0.3*y + 0.1*δ^2 + 0.1*x^2, 0.35 + 0.1*px + 0.1*x*δ)
    s = 1/sqrt(1 + n[1]^2 + n[2]^2 + n[3]^2)
    return DAMap(v=damp, q=[1, 0, 0, 0], nv=nv) ∘ DAMap(v=rot, q=[s, s*n[1], s*n[2], s*n[3]], nv=nv) ∘ DAMap(v=kick, q=[1, 0, 0, 0], nv=nv)
  end
  function oneturn(o, nv, alpha, canonise)
    m = onemap(o, nv, alpha)
    alpha == 0 && @test norm(TI.norm_tps.(NNF.checksymp(m))) < 1e-13
    a = factorise(normal(m); canonise=canonise, damping=alpha > 0).a
    phase, damp, spin_phase = [zero(a.v[1]) for _ in 1:nv-2], [zero(a.v[1]) for _ in 1:2], [zero(a.v[1])]
    factorise(m ∘ a; canonise=canonise, damping=alpha > 0, phase=phase, damp=damp, spin_phase=spin_phase)
    return phase, damp, spin_phase
  end
  # The coefficient of J₁^k J₂^j δ^l
  coef(t, nv, (k, j, l)) = TI.getm(t, nv == 5 ? [k, k, j, j, 0, l] : [k, k, j, j, l])
  terms(o) = [(k, j, l) for k in 0:o for j in 0:o for l in 0:o if 2*k+2*j+l <= o]

  # FPP: c_normal, c_full_canonise and one turn (order 3): tunes, slip (coasting), spin tune
  fpp = Dict(4 => [(0, 0, 0) => [0.289834040794, 0.370220683802, -0.170347858333],
                (0, 0, 1) => [0.009760715993, -0.013126585690, -0.009663471274],
                (0, 0, 2) => [0.000134684172, 0.000567701772, -0.019611157046],
                (0, 0, 3) => [0.000000000000, 0.000000000000, 0.002110653074],
                (0, 1, 0) => [-0.012356747373, -0.010532372460, 0.005710954914],
                (0, 1, 1) => [0.000000000000, 0.000000000000, -0.001717372198],
                (1, 0, 0) => [0.047579235740, -0.012356747373, -0.001406239853],
                (1, 0, 1) => [0.000000000000, 0.000000000000, 0.003409129042]],
             5 => [(0, 0, 0) => [0.289834040794, 0.370220683802, 0.000000000000, -0.170347858333],
                (0, 0, 1) => [0.009760715993, -0.013126585690, 0.096120788619, -0.009663471274],
                (0, 0, 2) => [0.000134684172, 0.000567701772, 0.050268373396, -0.019611157046],
                (0, 0, 3) => [0.000000000000, 0.000000000000, -0.000187024732, 0.002110653074],
                (0, 1, 0) => [-0.012356747373, -0.010532372460, -0.082476770342, 0.005710954914],
                (0, 1, 1) => [0.000000000000, 0.000000000000, 0.007133950862, -0.001717372198],
                (1, 0, 0) => [0.047579235740, -0.012356747373, 0.061328387315, -0.001406239853],
                (1, 0, 1) => [0.000000000000, 0.000000000000, 0.001692491221, 0.003409129042]])
  for nv in (4, 5)
    phase, _, spin_phase = oneturn(3, nv, 0.0, 2)
    for (o, ref) in fpp[nv]
      diff = [coef(t, nv, o) for t in [phase; spin_phase]] - ref
      sum(o) == 0 && (diff = rem.(diff, 1, RoundNearest))
      @test norm(diff) < 2e-12
    end
  end

  # phase and damp are right to one order less than the map, and the terms of its order are 0; the
  # slip and the spin phase are right to the order of the map
  for (nv, alpha) in ((4, 0.0), (4, 0.03), (5, 0.0)), canonise in (1, 2)
    ref = oneturn(5, nv, alpha, canonise)
    for o in 1:4
      phase, damp, spin_phase = oneturn(o, nv, alpha, canonise)
      for (t, r, known) in [((phase[i], ref[1][i], i == 3 ? o : o-1) for i in 1:nv-2)...;
                            ((damp[i], ref[2][i], o-1) for i in 1:2)...; (spin_phase[1], ref[3][1], o)]
        dif(m) = coef(t, nv, m) - (sum(m .* (2, 2, 1)) <= known ? coef(r, nv, m) : 0)
        @test all(m -> abs(sum(m) == 0 ? rem(dif(m), 1, RoundNearest) : dif(m)) < 1e-11, terms(o))
      end
    end
  end
  # (control: the terms that phase does not know are not 0)
  @test all(m -> abs(coef(oneturn(5, 4, 0.0, 2)[1][1], 4, m)) > 1e-3, ((1, 0, 0), (0, 0, 1)))

  # The stochastic matrix: the factors compose to that of a, r has none
  m = onemap(3, 4, 0.03)
  s = [2.0 0.3 0.1 0.0; 0.3 1.0 0.0 0.2; 0.1 0.0 1.5 0.2; 0.0 0.2 0.2 1.0]
  a = normal(m)
  a = DAMap(v=a.v[1:4], q=a.q, s=s, nv=4)
  for canonise in -1:2
    f = factorise(a; canonise=canonise) # (damping is true with a stochastic matrix)
    @test norm((f.as ∘ f.a0 ∘ f.a1 ∘ f.a2).s - f.a.s) < 1e-13
    @test norm((f.a ∘ f.r).s - s) < 1e-13 && norm(f.a.s) > 1
    @test norm(f.a ∘ f.r - a) < 1e-12
  end
end

@testset "Spin canonisation around a ring" begin
  # A ring of two maps with spin, m = m2 ∘ m1: m1 a rotation (tunes 0.29, 0.37, spin tune about
  # 0.28), m2 a nonlinear kick with parameters δ, k and dispersion; 4D and coasting. With snake, the
  # spin is turned by π around x at the end of m1 and back in m2: n0 points down there. With flat,
  # n0 is vertical on the orbit at the parameters 0; down reverses the spin rotations of the ring
  function ring(d, nv; snake=false, flat=false, down=false)
    z = [TI.mono(d, i) for i in 1:TI.ndiffs(d)]
    x, px, y, py = z[1:4]
    δ, k = z[nv+1:nv+2]
    r(q, a, b) = (cospi(2q)*a + sinpi(2q)*b, cospi(2q)*b - sinpi(2q)*a)
    rot = [r(0.29, x, px)..., r(0.37, y, py)...]
    nv == 5 && push!(rot, z[5] + 0.1*δ + 0.05*δ^2)
    n = flat ? (0.2*x+0.1*δ, 1.17+0.3*y+0.1*k+0.1*x^2, 0.1*px) :
               (0.21+0.2*x+0.1*δ, 0.43+0.3*y+0.1*k+0.1*x^2, 1.07+0.1*px)
    down && (n = .-n)
    s = 1/sqrt(1 + n[1]^2 + n[2]^2 + n[3]^2)
    m1 = DAMap(v=rot, q=[s, s*n[1], s*n[2], s*n[3]], nv=nv)
    H = 0.1*x^3 - 0.2*x*y^2 + 0.05*x*y*(1+k) + 0.1*(k+δ)*x^2 + 0.2*(k-δ)*y^2 + 0.03*px*y + 0.1*x^4 +
        0.04*x^3*δ + 0.1*x*δ + 0.05*y*δ^2 + 0.02*x*δ*k
    F = [-TI.deriv(H, 2), TI.deriv(H, 1), -TI.deriv(H, 4), TI.deriv(H, 3)]
    nv == 5 && push!(F, -TI.deriv(H, 6))
    kick = exp(VectorField(v=F), DAMap(v=z[1:nv], nv=nv))
    n = ((flat ? 0.0 : 0.1)+0.1*δ+0.2*y, 0.05*x, 0.02*px*k)
    s = 1/sqrt(1 + n[1]^2 + n[2]^2 + n[3]^2)
    m2 = DAMap(v=kick.v[1:nv], q=[s, s*n[1], s*n[2], s*n[3]], nv=nv)
    if snake
      turn(sgn) = DAMap(v=z[1:nv], q=[cos(pi/2)+0*x, sgn*sin(pi/2)+0*x, 0*x, 0*x], nv=nv)
      m1, m2 = turn(1) ∘ m1, m2 ∘ turn(-1)
    end
    return m1, m2
  end
  # The spin part of a on the closed orbit (a function of the parameters), the vector e rotated by q
  orbitq(a) = Quaternion([TI.par(a.q[i], zeros(Int, NNF.nvars(a))) for i in 1:4]...)
  rotate(q, e) = (o = zero(q.q0); p = q*Quaternion(o, o+e[1], o+e[2], o+e[3])*inv(q); [p.q1, p.q2, p.q3])
  # l, n, m (the invariant frame field) on the closed orbit: x̂, ŷ, ẑ rotated by the spin part
  frame(a) = [rotate(orbitq(a), e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
  dif(v1, v2) = sum(TI.norm_tps.(v1 .- v2))
  tol = 1e-10

  # A flat ring whose closed orbit spin tune is an integer (40, with the energy dependence 40 δ): n0 = ŷ, nothing has to be
  # removed (it was NaN: acos gave a spin tune off by 1e-8 or 0). Without any rotation n0 is not defined
  let d = Descriptor(4, 3; np=1, po=3, to=3), x = vars(d), δ = TI.mono(d, 5), c = cos(0.7), s = sin(0.7)
    v = [c*x[1] + s*x[2], c*x[2] - s*x[1], 0.6*x[3] + 0.8*x[4], 0.6*x[4] - 0.8*x[3]]
    half = 40*pi*(1 + δ) + 0.05*x[1]
    for sgn in (1, -1) # (rounding errors of either sign on the orbit)
      a = normal(DAMap(v=v, q=[cos(half), 0*δ, sgn*sin(half), 0*δ], nv=4, np=1))
      n = frame(a)[2]
      @test TI.scalar(n[2]) ≈ 1 && TI.norm_tps(n[1]) + TI.norm_tps(n[3]) < 1e-14
      @test norm(a) < 10
    end
    @test_throws "n0 is not defined" normal(DAMap(v=v, q=[sqrt(1 - x[1]^2/100), 0*δ, x[1]/10, 0*δ], nv=4, np=1))
    # The sign of n0 as in FPP: up, whatever the sign of the axis of the quaternion, and the spin tune
    # with it (numbers from FPP's c_normal: a rotation by 2πt around the axis sgn*n0)
    for n0 in ([0, 1, 0], [0.6, 0.64, 0.48], [0.6, 0.05, 0.8]/norm([0.6, 0.05, 0.8])),
        (sgn, t, tune) in ((1, 0.2, -0.2), (-1, 0.2, 0.2), (1, 0.8, -0.8), (-1, 0.8, 0.8), (1, 1.2, 0.8), (-1, 1.2, -0.8))
      m = DAMap(v=v, q=[cospi(t) + 0*δ; sgn*sinpi(t)*n0 .+ 0*δ], nv=4, np=1)
      a = normal(m)
      @test norm(TI.scalar.(frame(a)[2]) - n0) < 1e-14
      q = TI.scalar.(collect((inv(a) ∘ m ∘ a).q))
      @test abs(q[2]) + abs(q[4]) < 1e-14 && -atan(q[3], q[1])/pi ≈ tune
    end
  end

  for nv in (4, 5), (snake, flat, down) in ((false, false, false), (true, false, false),
                                            (true, true, false), (false, true, true))
    d = Descriptor(nv, 5; np=2, po=5, ko=5, to=5)
    m1, m2 = ring(d, nv; snake, flat, down)
    m = m2 ∘ m1
    a = normal(m)
    # n0 points up at the start (whatever the sense of the spin rotation), and down behind the snake
    n0y(a) = TI.scalar(frame(a)[2][2])
    @test n0y(a) > 0.1 && (!flat || n0y(a) ≈ 1)
    @test (n0y(m1 ∘ a) < -0.1) == snake
    for canonise in (0, 1, 2) # n0 = -ŷ: the canonisation of the spin is not defined
      @test_throws "not defined" factorise(DAMap(v=a.v[1:nv], q=[0, 1, 0, 0], nv=nv); canonise=canonise)
    end
    for canonise in (1, 2)
      snake && flat && break # (n0 = -ŷ at the end of m1)
      # around the ring: a1 = canonised m1 ∘ a at the end of m1, then m2 ∘ a1; the spin phase
      # advances add up to the spin tune, and canonise = 2 is back at the canonised a
      nu, nu1, nu2 = [zero(m.v[1])], [zero(m.v[1])], [zero(m.v[1])]
      f = factorise(a; canonise=canonise)
      factorise(m ∘ f.a; canonise=canonise, spin_phase=nu)
      a1 = factorise(m1 ∘ f.a; canonise=canonise, spin_phase=nu1).a
      f2 = factorise(m2 ∘ a1; canonise=canonise, spin_phase=nu2)
      dnu = nu1[1] + nu2[1] - nu[1]
      @test abs(rem(TI.scalar(dnu), 1, RoundNearest)) < tol
      @test TI.norm_tps(dnu - TI.scalar(dnu)) < tol
      @test canonise == 1 || sum(i -> TI.norm_tps(f2.a.q[i] - f.a.q[i]), 1:4) < 1e-9 # (q up to 1e3)
      # l0 and m0, equal to l and m at the start and transported by the spin of m1 on the closed
      # orbit, are at the end of m1 l and m rotated around n by the spin phase advance (not by its
      # opposite: control); n is transported to n
      l, n, mv = frame(f.a)
      l1, n1, m1v = frame(a1)
      Q1 = orbitq(m1 ∘ NNF.factorise_a0(f.a))
      c1, s1 = cos(2*pi*TI.par(nu1[1], zeros(Int, nv))), sin(2*pi*TI.par(nu1[1], zeros(Int, nv)))
      @test dif(rotate(Q1, n), n1) < tol
      @test dif(rotate(Q1, l), c1 .* l1 .+ s1 .* m1v) < tol
      @test dif(rotate(Q1, mv), -s1 .* l1 .+ c1 .* m1v) < tol
      @test dif(rotate(Q1, l), c1 .* l1 .- s1 .* m1v) > 1e-2
    end

    # Without a current Descriptor in GTPSA (no TPS may be made with it, only with that of the map)
    current = GTPSA.desc_current
    for canonise in (0, 1, 2)
      f = factorise(normal(m); canonise=canonise)
      GTPSA.desc_current = Descriptor(Ptr{GTPSA.Desc}(C_NULL))
      try
        f0 = factorise(normal(m); canonise=canonise)
        @test all(i -> TI.norm_tps(f0.a.q[i] - f.a.q[i]) == 0, 1:4)
      finally
        GTPSA.desc_current = current
      end
    end

    # The canonisation is continuous in n0, also where n0 is horizontal or points down
    n1 = frame(a)[2]
    tilted(n0y) = begin # a rotated so that n0 is along x, with the given n0y
      e = TI.scalar.(n1); t = [sqrt(1 - n0y^2), n0y, 0]
      c, w = 1 + sum(e .* t), [e[2]*t[3] - e[3]*t[2], e[3]*t[1] - e[1]*t[3], e[1]*t[2] - e[2]*t[1]]
      rot = DAMap(v=[TI.mono(d, i) for i in 1:nv], q=[c; w] ./ sqrt(c^2 + sum(abs2, w)) .+ 0*TI.mono(d, 1), nv=nv)
      nu = [zero(m.v[1])]
      f = factorise(rot ∘ a; canonise=2, spin_phase=nu)
      ([TI.scalar.(e) for e in frame(f.a)], TI.scalar(nu[1]))
    end
    function jump(h1, h2)
      (f1, nu1), (f2, nu2) = tilted(h1), tilted(h2)
      return maximum(norm.(f1 .- f2)), abs(nu1 - nu2)
    end
    for n0y in (0, -0.5, -0.9)
      @test maximum(jump(n0y + 1e-10, n0y - 1e-10)) < 1e-8
    end
    @test maximum(jump(-0.4, -0.6)) > 0.1 # (control)

    flat && continue
    # The dependence on the parameters, at δ = 0.02, k = 0.01, against the map at these values around
    # its closed orbit (by Newton iterations), with canonise = 0 (TPSAMap: compositions with the
    # constant parts). The frame at the parameters 0 differs (control)
    z = [TI.mono(d, i) for i in 1:TI.ndiffs(d)]
    p = [0.02, 0.01]
    tm(v) = TPSAMap(v=v, nv=nv, q=[1+0*z[1], 0*z[1], 0*z[1], 0*z[1]])
    mt = TPSAMap(m)
    orbit = zeros(nv)
    M = (I - NNF.jacobian(m)[1:nv, 1:nv])[1:4, 1:4]
    for _ in 1:20
      res = [TI.scalar(t) for t in (mt ∘ tm([orbit .+ 0*z[1]; p .+ 0*z[1]])).v[1:nv]] .- orbit
      orbit[1:4] .+= M \ res[1:4]
    end
    mp = DAMap(tm([z[1:nv] .- orbit; z[nv+1:end]]) ∘ mt ∘ tm([z[1:nv] .+ orbit; p .+ 0*z[1]]))
    nv == 5 && TI.seti!(mp.v[5], 0, 0) # (the shift of t on the orbit)
    @test norm(TI.scalar.(mp.v[1:4])) < 1e-15 && norm(orbit) > 1e-3
    fp = factorise(normal(mp); canonise=0)
    nup = [0.0]
    factorise(mp ∘ fp.a; canonise=0, spin_phase=nup)
    f = factorise(a; canonise=1)
    nu = [zero(m.v[1])]
    factorise(m ∘ f.a; canonise=1, spin_phase=nu)
    at_p(t) = TI.scalar(t ∘ DAMap(v=[z[1:nv]; p .+ 0*z[1]], nv=nv, q=[1, 0, 0, 0]))
    @test norm(reduce(vcat, frame(fp.a)) .- at_p.(reduce(vcat, frame(f.a)))) < 1e-14
    @test norm(reduce(vcat, frame(fp.a)) .- TI.scalar.(reduce(vcat, frame(f.a)))) > 1e-4
    @test abs(rem(nup[1] - at_p(nu[1]), 1, RoundNearest)) < 1e-14
    @test abs(rem(nup[1] - TI.scalar(nu[1]), 1, RoundNearest)) > 1e-4
  end

  # Against FPP (c_normal and c_full_canonise, one plane, with and without damping): the canonised
  # spin part and the terms 1, J, J² of the spin tune. (With damping the spin tune is from FPP's
  # inv(a) ∘ m ∘ a: the nu_spin it returns has another term in J², 8.4e-6)
  for (alpha, q0, q2, tune) in
      ((0.0, [0.9287841915, -0.0169678559, 0.0023018118, -0.0044945501],
        [0, -0.0128530312, -0.0134321788, 0.0128530312], [-0.1703478583, 0.0035259637, 0.0008403542]),
       (0.05, [0.9287841915, -0.0171488928, 0.0021202113, -0.0050423787],
        [0, -0.0125067246, -0.0151654244, 0.0125067246], [-0.1703478583, 0.0041833640, -0.0001808716]))
    x, p = vars(Descriptor(2, 5))
    k = p + 0.4*x^2 + 0.3*x^3
    n = (0.21 + 0.2*x, 0.43 + 0.3*p + 0.1*x^2, 0.35 + 0.1*p)
    s = 1/sqrt(1 + n[1]^2 + n[2]^2 + n[3]^2)
    m = DAMap(v=[x, p*exp(-2*alpha*x^2)], q=[1, 0, 0, 0], nv=2) ∘ 
        DAMap(v=exp(-alpha)*[cospi(0.58)*x + sinpi(0.58)*k, cospi(0.58)*k - sinpi(0.58)*x], q=[s, s*n[1], s*n[2], s*n[3]], nv=2)
    a = factorise(normal(m); canonise=2, damping=true).a
    coefs(t) = [TI.getm(t, o) for o in ([0, 0], [2, 0], [1, 1], [0, 2])]
    @test norm(coefs(a.q.q0) - q0) < 1e-9
    @test norm(coefs(a.q.q2) - q2) < 1e-9
    c = c_map(m)
    R = inv(c) ∘ inv(a) ∘ m ∘ a ∘ c
    for damping in (true, false) # (without the keyword the dilations of the amplitudes are removed too)
      nu = [zero(x)]
      f = factorise(m ∘ a; canonise=2, damping=damping, spin_phase=nu)
      @test norm([TI.getm(nu[1], [i, i]) for i in 0:2] - tune) < 1e-9
      # the spin tune is that of inv(a) ∘ m ∘ a and of r in all terms, and the canonised a is the same
      @test TI.norm_tps(complex(nu[1]) + atan(R.q.q2/R.q.q0)/pi) < tol
      r = inv(c) ∘ f.r ∘ c
      @test TI.norm_tps(complex(nu[1]) + atan(r.q.q2/r.q.q0)/pi) < tol
      @test norm(f.a ∘ f.r - m ∘ a) < tol
      @test !damping || norm(f.a - a) < tol
    end
  end
end

@testset "Another TPSA library" begin
  # The same numbers as with GTPSA, bitwise, with types without the supertypes of TPSAInterface (wrapped_tpsa.jl). A damped map
  # of two planes with spin and a parameter k
  Re = WrappedTPSA.Re
  @test !(Re <: TI.AbstractTPS)
  function oneturn(T)
    d = Descriptor(4, 3; np=1, po=3, to=3)
    x1, p1, x2, p2, k = [T(TI.mono(d, i)) for i in 1:5]
    c(q, a, b) = 0.99*(cospi(2q)*a + sinpi(2q)*b)
    b1, b2 = p1 - 0.3*x1^2 + 0.3*x2^2 + 0.1*k*x1, p2 + 0.6*x1*x2 - 0.2*k*x2
    n = (0.2*x1, 0.43 + 0.3*x2 + 0.1*k, 0.1*p1)
    s = 1/sqrt(1 + n[1]^2 + n[2]^2 + n[3]^2)
    return DAMap(v=[c(0.29, x1, b1), c(0.29, b1, -x1), c(0.37, x2, b2), c(0.37, b2, -x2)], q=[s, s*n[1], s*n[2], s*n[3]], nv=4, np=1)
  end
  numbers(t) = [TI.geti(t, i) for i in 0:TI.nmonos(t)-1]
  numbers(m::DAMap) = [numbers.(m.v); [numbers(m.q[i]) for i in 1:4]]
  m, m2 = oneturn(identity), oneturn(Re)
  a, a2 = normal(m), normal(m2)
  @test eltype(a2.v) == Re && numbers(a) == numbers(a2)
  @test numbers(inv(a) ∘ m ∘ a) == numbers(inv(a2) ∘ m2 ∘ a2)
  for canonise in 0:2
    f, f2 = factorise(a; canonise, damping=true), factorise(a2; canonise, damping=true)
    for k in (:as, :a0, :a1, :a2, :a, :r)
      @test numbers(f[k]) == numbers(f2[k])
    end
  end
end

@testset "Canonisation with damping" begin
    d = Descriptor(4, 4; np=1, po=4, ko=4, to=4)
    z = [TI.mono(d, i) for i in 1:5]
    # Coupled nonlinear symplectic map, then a different damping of each coordinate. The parameter k 
    # is a variable of the TPSA, or a number
    function damped(z, k)
      rot = DAMap(v=[cospi(2*0.29)*z[1]+sinpi(2*0.29)*z[2], cospi(2*0.29)*z[2]-sinpi(2*0.29)*z[1],
                     cospi(2*0.37)*z[3]+sinpi(2*0.37)*z[4], cospi(2*0.37)*z[4]-sinpi(2*0.37)*z[3]], nv=4)
      H = 0.1*z[1]^3 - 0.2*z[1]*z[3]^2 + 0.05*z[1]*z[3]*(1+k) + 0.1*k*z[1]^2 + 0.2*k*z[3]^2 + 0.03*z[2]*z[3] + 0.1*z[1]^4
      kick = exp(VectorField(v=[TI.deriv(H, 2), -TI.deriv(H, 1), TI.deriv(H, 4), -TI.deriv(H, 3)]), rot)
      return DAMap(v=[(0.98-0.01*k)*z[1], 0.95*z[2]+0.01*z[2]*z[1]^2, (0.97+0.02*k)*z[3], 0.96*z[4]], nv=4) ∘ kick
    end
    m = damped(z, z[5])
    a = normal(m)
    c = c_map(m)
    dif(m1, m2) = norm(TI.norm_tps.(m1.v .- m2.v))
    tps0() = [zero(z[1]), zero(z[1])]
    linear(a) = [TI.par(a.v[row], [Int(j == col) for j in 1:4]) for row in 1:4, col in 1:4]
    tol = 1e-12

    for canonise in (1, 2)
      phase, damp = tps0(), tps0()
      f = factorise(a; canonise=canonise, damping=true, phase=phase, damp=damp)
      @test dif(f.a ∘ f.r, a) < tol
      @test dif(f.a0 ∘ f.a1 ∘ f.a2, f.a) < tol
      A = linear(f.a)
      for i in 1:2 # for all values of the parameter
        @test TI.norm_tps(TI.cutord(sum(A[2*i-1,2*j-1]*A[2*i,2*j]-A[2*i-1,2*j]*A[2*i,2*j-1] for j in 1:2) - 1, 4)) < tol
      end

      # Any other normalizing map a ∘ C has the same canonical form, and the phases and dampings 
      # differ by those of C. C: rotations and dilations in phasors, dependent on k (and on the amplitudes)
      w = [TI.mono(ComplexF64, d, i) for i in 1:4]
      J = canonise == 1 ? 0 : 0.3*w[1]*w[2] - 0.2*w[3]*w[4]
      k = z[5]
      g = [(0.05 + 0.2im)*(1+k) + (0.1 - 0.1im)*J, (-0.1 + 0.1im)*(1-k) + (0.1 + 0.2im)*J]
      gc = [(0.05 - 0.2im)*(1+k) + (0.1 + 0.1im)*J, (-0.1 - 0.1im)*(1-k) + (0.1 - 0.2im)*J]
      Cp = exp(VectorField(v=[g[1]*w[1], gc[1]*w[2], g[2]*w[3], gc[2]*w[4]]), one(c))
      phaseC, dampC = tps0(), tps0()
      fC = factorise(a ∘ real(c ∘ Cp ∘ inv(c)); canonise=canonise, damping=true, phase=phaseC, damp=dampC)
      @test dif(fC.a, f.a) < tol
      for i in 1:2
        logC = log(TI.divdiff(Cp.v[2*i-1], 2*i-1))
        dphase = TI.cutord(complex(phaseC[i]) - complex(phase[i]) ∘ Cp + imag(logC)/(2*pi), 4)
        ddamp = TI.cutord(complex(dampC[i]) - complex(damp[i]) ∘ Cp + real(logC), 4)
        @test abs(rem(real(TI.scalar(dphase)), 1, RoundNearest)) < tol
        @test TI.norm_tps(dphase - TI.scalar(dphase)) < tol
        @test TI.norm_tps(ddamp) < tol
      end

      # Over one turn: tunes and damping decrements
      phase1, damp1 = tps0(), tps0()
      f1 = factorise(m ∘ f.a; canonise=canonise, damping=true, phase=phase1, damp=damp1)
      @test norm(TI.norm_tps.(linear(f1.a) .- linear(f.a))) < tol
      @test canonise == 1 || dif(f1.a, f.a) < tol # (the phase depends on the amplitudes)
      mu = log.(filter(x->imag(x) > 0, NNF.mat_eigen(NNF.jacobian(m, NNF.HVARS)).values))
      @test sort(TI.scalar.(damp1)) ≈ sort(-real.(mu))
      @test sort(cospi.(2 .* TI.scalar.(phase1))) ≈ sort(cos.(imag.(mu)))
    end

    # The Taylor series in the parameter against the linear canonisation at a value of the parameter
    f, damp = nothing, tps0()
    f = factorise(a; canonise=1, damping=true, damp=damp)
    at(t, k0) = sum(TI.getm(t, [0,0,0,0,n])*k0^n for n in 0:3)
    err = map((0.02, 0.01)) do k0
      ak = DAMap(v=vars(Descriptor(4, 1)), nv=4)
      NNF.setray!(ak.v, v_matrix=at.(linear(a), k0))
      dampk = zeros(2)
      fk = factorise(ak; canonise=0, damping=true, damp=dampk)
      norm(NNF.jacobian(fk.a) - at.(linear(f.a), k0)) + norm(dampk - at.(damp, k0))
    end
    @test err[1] < 1e-6
    @test 14 < err[1]/err[2] < 18 # error O(k^4)

    # First and second derivatives with respect to the parameter against finite differences (5 points) 
    # of the same calculation with a number k, from the map to the canonisation and one turn
    z0 = vars(Descriptor(4, 4))
    h = 1e-3
    fd(f, n) = n == 1 ? (f(-2*h) - 8*f(-h) + 8*f(h) - f(2*h))/(12*h) :
                        (-f(-2*h) + 16*f(-h) - 30*f(0) + 16*f(h) - f(2*h))/(12*h^2)
    function oneturn(z, k, canonise)
      mk = damped(z, k)
      ak = factorise(normal(mk); canonise=canonise, damping=true).a
      phase1, damp1 = [zero(z[1]), zero(z[1])], [zero(z[1]), zero(z[1])]
      factorise(mk ∘ ak; canonise=canonise, damping=true, phase=phase1, damp=damp1)
      return ak.v[1:4], phase1, damp1
    end
    for canonise in (1, 2), n in (1, 2)
      a1, phase, damp = oneturn(z, z[5], canonise)
      # canonise=1: the linear part of a, and the phases and dampings, do not depend on the amplitudes. 
      # canonise=2: all terms. The TPSA has total order 4, phases and dampings are known to order 3
      for (i, t, ords) in ((1, a1, canonise == 1 ? (1:1) : (1:4-n)), (2, phase, 0:(canonise-1)*(3-n)),
                           (3, damp, 0:(canonise-1)*(3-n)))
        monos = [[o...] for o in Iterators.product(0:3, 0:3, 0:3, 0:3) if sum(o) in ords]
        deriv = [factorial(n)*TI.getm(tj, [o; n]) for tj in t for o in monos]
        @test norm(deriv) > 1e-4
        @test norm(deriv - fd(k->[TI.getm(tj, o) for tj in oneturn(z0, k, canonise)[i] for o in monos], n)) < 1e-7
      end
      # The damping decrements and tunes also from the eigenvalues of the matrix, without a normal form
      dmu = fd(k->sort(log.(filter(x->imag(x) > 0, NNF.eigvals(NNF.jacobian(damped(z0, k), NNF.HVARS)))), by=x->-real(x)), n)
      p = sortperm(TI.scalar.(damp))
      @test norm([factorial(n)*TI.getm(damp[i], [0,0,0,0,n]) for i in p] + real.(dmu)) < 1e-7
      @test norm(abs.([factorial(n)*TI.getm(phase[i], [0,0,0,0,n]) for i in p]) - abs.(imag.(dmu))/(2*pi)) < 1e-7
    end

    @test_throws ErrorException factorise(DAMap(v=z, nv=3, np=2); canonise=1, damping=true)
end

@testset "Canonisation with damping at high orders" begin
    # With damping, the tune shifts removed one after another do not commute: from order 7 their
    # product differs from the exponential of their sum
    # One turn m2 ∘ m1, with damping that depends on the amplitude in m2
    function damped(z)
      rot = DAMap(v=[cospi(2*0.23)*z[1]+sinpi(2*0.23)*z[2], cospi(2*0.23)*z[2]-sinpi(2*0.23)*z[1]], nv=2)
      H = 0.3*z[1]^3 + 0.5*z[1]^4 + 0.2*z[1]^2*z[2]
      kick = exp(VectorField(v=[TI.deriv(H, 2), -TI.deriv(H, 1)]), rot)
      return DAMap(v=[0.9*z[1] + 0.3*z[1]*(z[1]^2+z[2]^2), 0.85*z[2] + 0.3*z[2]*(z[1]^2+z[2]^2)], nv=2), kick
    end
    dif(m1, m2) = norm(TI.norm_tps.(m1.v[1:2] .- m2.v[1:2]))/norm(TI.norm_tps.(m2.v[1:2]))
    tol = 1e-12
    results = map((7, 9)) do no
      d = Descriptor(2, no)
      z = [TI.mono(d, i) for i in 1:2]
      m2, m1 = damped(z)
      m = m2 ∘ m1
      a = normal(m)
      c = c_map(m)
      phase, damp = [zero(z[1])], [zero(z[1])]
      f = factorise(a; canonise=2, damping=true, phase=phase, damp=damp)
      @test dif(f.a ∘ f.r, a) < tol
      @test dif(f.a0 ∘ f.a1 ∘ f.a2, f.a) < tol
      # The canonical form (Forest's Eq. 7.20): no terms ζ f(J) in the single Lie exponent of a2
      kernel(a2) = (h = log(inv(c) ∘ a2 ∘ c); maximum(k->abs(TI.getm(h.v[1], [k+1, k])), 1:div(no-1, 2)))
      @test kernel(f.a2) < tol
      @test kernel(factorise(a ∘ f.r; canonise=1, damping=true).a2) > 1e-2 # (control)
      # a ∘ C with C a rotation and dilation in phasors that depend on the amplitude, to order 3 in it
      w = [TI.mono(ComplexF64, d, i) for i in 1:2]
      J = w[1]*w[2]
      g = 0.4 + 0.3im + (0.5 + 0.7im)*J + (-0.6 + 0.2im)*J^2 + 0.8*J^3
      gc = 0.4 - 0.3im + (0.5 - 0.7im)*J + (-0.6 - 0.2im)*J^2 + 0.8*J^3
      Cp = exp(VectorField(v=[g*w[1], gc*w[2]]), one(c))
      phaseC, dampC = [zero(z[1])], [zero(z[1])]
      fC = factorise(a ∘ real(c ∘ Cp ∘ inv(c)); canonise=2, damping=true, phase=phaseC, damp=dampC)
      @test dif(fC.a, f.a) < tol
      logC = log(TI.divdiff(Cp.v[1], 1))
      dphase = TI.cutdiff(complex(phaseC[1]) - complex(phase[1]) ∘ Cp + imag(logC)/(2*pi), 1)
      ddamp = TI.cutdiff(complex(dampC[1]) - complex(damp[1]) ∘ Cp + real(logC), 1)
      @test abs(rem(real(TI.scalar(dphase)), 1, RoundNearest)) < tol
      @test TI.norm_tps(dphase - TI.scalar(dphase)) < tol*TI.norm_tps(phaseC[1])
      @test TI.norm_tps(ddamp) < tol*TI.norm_tps(dampC[1])
      # One turn later the same canonical form
      phase1, damp1 = [zero(z[1])], [zero(z[1])]
      f1 = factorise(m ∘ f.a; canonise=2, damping=true, phase=phase1, damp=damp1)
      @test dif(f1.a, f.a) < tol
      # with the phase and damping of the normal form inv(a) ∘ m ∘ a
      same(t1, t2) = TI.norm_tps(TI.cutdiff(complex(t1) - t2, 1)) < tol*TI.norm_tps(t2)
      logR = log(TI.divdiff((inv(c) ∘ inv(f.a) ∘ m ∘ f.a ∘ c).v[1], 1))
      @test same(phase1[1], -imag(logR)/(2*pi))
      @test same(damp1[1], -real(logR))
      # Phase advance and damping around the ring: those of the second part are at the amplitude left
      # after the first (r of the first part), not at the initial amplitude (control)
      phasep, dampp = ([zero(z[1])], [zero(z[1])]), ([zero(z[1])], [zero(z[1])])
      fp = factorise(m1 ∘ f.a; canonise=2, damping=true, phase=phasep[1], damp=dampp[1])
      factorise(m2 ∘ fp.a; canonise=2, damping=true, phase=phasep[2], damp=dampp[2])
      r1 = inv(c) ∘ fp.r ∘ c
      turns = round(TI.scalar(phasep[1][1] + phasep[2][1] - phase1[1]))
      @test same(phasep[1][1] + complex(phasep[2][1]) ∘ r1 - turns, complex(phase1[1]))
      @test same(dampp[1][1] + complex(dampp[2][1]) ∘ r1, complex(damp1[1]))
      @test !same(phasep[1][1] + phasep[2][1] - turns, complex(phase1[1]))
      return d, phase1[1], damp1[1]
    end
    # The tunes and damping decrements of order 7 are those of order 9 (where known)
    (d7, ph7, dm7), (_, ph9, dm9) = results
    for (t7, t9) in ((ph7, ph9), (dm7, dm9))
      @test TI.norm_tps(t7 - TI.cutdiff(TPS64(t9, d7), 1)) < tol*TI.norm_tps(t9)
    end

    # Against FPP (c_normal and c_full_canonise, with n_cai = -i for the same J), and tracking
    err = map((0.08, 0.04)) do A
      z = vars(Descriptor(2, 7))
      p = z[2] + 0.4*z[1]^2 + 0.3*z[1]^3
      rot = [cospi(2*0.29)*z[1] + sinpi(2*0.29)*p, cospi(2*0.29)*p - sinpi(2*0.29)*z[1]]
      m = DAMap(v=[z[1], z[2]*exp(-0.1*z[1]^2)], nv=2) ∘ DAMap(v=exp(-0.05)*rot, nv=2)
      a = factorise(normal(m); canonise=2, damping=true).a
      phase, damp = [zero(z[1])], [zero(z[1])]
      factorise(m ∘ a; canonise=2, damping=true, phase=phase, damp=damp)
      # Coefficients of 1, J, J², J³. FPP: from inv(a) ∘ m ∘ a with its canonised a. (The phase that
      # c_full_canonise returns has other terms in J³, 0.005722 and -0.001426: it adds the exponents)
      nu = [TI.getm(phase[1], [k, k]) for k in 0:3]
      alpha = [TI.getm(damp[1], [k, k]) for k in 0:3]
      @test nu ≈ [0.29, -0.035882977734730, -0.011180231039662, 0.005609988877513] rtol=1e-11
      @test alpha ≈ [0.05, 0.022620935450899, 0.000508427777078, -0.001419803562525] rtol=1e-11
      @test [TI.getm(a.v[1], o) for o in ([1,0], [2,0], [3,0], [2,1], [1,2])] ≈ 
            [1, -0.076341867075701, 0.009079408542809, -0.101412940442863, -0.014220228721578] rtol=1e-11
      # 20 turns with m, against ζ -> ζ exp(-alpha(J) - 2πi nu(J)) in the coordinates of a
      ev(m, x) = [sum(TI.getm(t, [i, j])*x[1]^i*x[2]^j for i in 0:7 for j in 0:7-i) for t in m.v]
      x, zeta, ai = ev(a, [A, 0]), complex(A)/sqrt(2), inv(a)
      maximum(1:20) do _
        x = ev(m, x)
        zeta *= exp(-evalpoly(abs2(zeta), alpha) - 2im*pi*evalpoly(abs2(zeta), nu))
        abs(complex(ev(ai, x)...)/sqrt(2) - zeta)/A
      end
    end
    @test err[1] < 1e-8
    @test 100 < err[1]/err[2] < 150 # only the truncation: relative error O(A^7)
end

@testset "Total order above the order of the variables" begin
    # Truncations of one map, with parameters δ and k, against the results with higher orders. With 
    # dispersion (a fixed point that depends on δ), the composition with the fixed point lowers the
    # order in the variables: terms that are dropped before would contribute to those of total order 
    # above mo, so only the terms up to total order mo can be right
    function testmap(d, dispersion)
      z = vars(d)
      δ, k = prms(d)
      rot(nu, x, px) = [cospi(2*nu)*x+sinpi(2*nu)*px, cospi(2*nu)*px-sinpi(2*nu)*x]
      H = 0.1*z[1]^3 - 0.2*z[1]*z[3]^2 + 0.05*z[1]*z[3]*(1+k) + 0.1*(k+δ)*z[1]^2 + 0.2*(k-δ)*z[3]^2 + 0.03*z[2]*z[3] +
          0.1*z[1]^4 + 0.04*z[1]^3*δ + dispersion*(0.1*z[1]*δ + 0.05*z[3]*δ^2 + 0.02*z[1]*δ*k)
      m = exp(VectorField(v=[-TI.deriv(H, 2), TI.deriv(H, 1), -TI.deriv(H, 4), TI.deriv(H, 3)]), 
              DAMap(v=[rot(0.29, z[1], z[2])..., rot(0.37, z[3], z[4])...], nv=4))
      q = [1, 0.1+0.2*z[1]+0.1*δ, 0.2+0.3*z[3]+0.1*k+0.1*z[1]^2, 0.5+0.1*z[2]]
      return DAMap(v=m.v[1:4], q=q./sqrt(sum(q.^2)), nv=4)
    end
    quat(m) = [m.q.q0, m.q.q1, m.q.q2, m.q.q3]
    truncated(m, d) = DAMap(v=[TPS64(t, d) for t in m.v[1:4]], q=[TPS64(t, d) for t in quat(m)], nv=4)
    function results(m)
      a = normal(m)
      c = c_map(m)
      R = inv(c) ∘ inv(a) ∘ m ∘ a ∘ c
      f = factorise(a; canonise=2)
      phase, phased, damp = ([zero(m.v[1]), zero(m.v[1])] for _ in 1:3)
      factorise(m ∘ f.a; canonise=2, phase=phase)
      factorise(m ∘ f.a; canonise=2, damping=true, phase=phased, damp=damp)
      return [inv(m).v[1:4]; R.v[1:4]; quat(R); f.a.v[1:4]], [phase; phased; damp]
    end
    for dispersion in (0, 1)
      m = testmap(Descriptor(4, 6; np=2, po=3, ko=3, to=8), dispersion)
      ref, refphase = results(truncated(m, Descriptor(4, 5; np=2, po=3, ko=3, to=7)))
      for (mo, to) in ((4, 4), (4, 5), (4, 6), (3, 5), (2, 4))
        d = Descriptor(4, mo; np=2, po=2, ko=2, to=to)
        res, phase = results(truncated(m, d))
        maxo = dispersion == 0 ? to : mo
        monos = [o for o in Iterators.product(0:mo, 0:mo, 0:mo, 0:mo, 0:2, 0:2) if sum(o) <= maxo && TI.isvalidm(d, o)]
        dif(t, t0, ms) = maximum(o->abs(TI.getm(t, o) - TI.getm(t0, o)), ms)
        @test maximum(i->dif(res[i], ref[i], monos), eachindex(res)) < 1e-9
        # Phases and dampings come from the terms of the map of one order more: 0 if the TPSA does not
        # have the product with the variable
        known(o, i) = TI.isvalidm(d, o .+ ntuple(j->j == i, 6))
        for (j, t) in enumerate(phase)
          i = isodd(j) ? 1 : 3
          @test dif(t, refphase[j], filter(o->known(o, i) && sum(o) < maxo, monos)) < 1e-9
          @test all(o->known(o, i) || TI.getm(t, o) == 0, monos)
        end
      end
    end
    # A symplectic map truncated at the order 3 of the variables is symplectic except for the terms that
    # the derivatives do not have
    d = Descriptor(4, 3; np=2, po=2, ko=2, to=5)
    @test norm(TI.norm_tps.(NNF.checksymp(truncated(testmap(Descriptor(4, 5; np=2, po=3, ko=3, to=7), 0), d)))) < 1e-12
end

@testset "Unstable modes" begin
  # M = T*K*inv(T) with T symplectic. K: rotations; one plane with real eigenvalues; both planes on a sum resonance, with
  # the complex eigenvalues g*exp(±iμ), exp(±iμ)/g
  rot(mu) = [cos(mu) sin(mu); -sin(mu) cos(mu)]
  planes(a, b) = [a zeros(2, 2); zeros(2, 2) b]
  function resonance(g, mu) # (x, y) -> g*R*(x, y), (px, py) -> R*(px, py)/g
    K = zeros(4, 4)
    K[[1, 3], [1, 3]], K[[2, 4], [2, 4]] = g*rot(mu), rot(mu)/g
    return K
  end
  S = planes([0 1; -1 0], [0 1; -1 0])
  T = planes([3.0 0; -0.7 1/3], [0.5 0; 0.2 2.0])*exp(S*[0.1 0.02 0.05 0.01; 0.02 0.2 0.03 0.04; 0.05 0.03 0.1 0.02; 0.01 0.04 0.02 0.3])
  map_(K) = DAMap(tpsa=Descriptor(4, 1), nv=4, np=0, v_matrix=T*K/T)
  damped = planes(0.99*rot(0.3), 0.98*rot(1.1))
  for K in (planes(rot(0.3), rot(1.1)), planes(rot(0.3), rot(-0.3 + 1e-3)), planes(rot(0.3), rot(0.3)), damped)
    @test normal(map_(K)) isa DAMap
  end
  for K in (planes([2.0 0; 0 0.5], rot(1.1)), planes(-[1.01 0; 0 1/1.01], rot(1.1)), resonance(5.0, 1.5), resonance(1.001, 0.4))
    M = T*K/T
    @test norm(M'*S*M - S) < 1e-12 && maximum(abs, NNF.mat_eigen(M; error_unstable=false).values) > 1.0009
    @test_throws "unstable" normal(map_(K))
  end
  # damping stronger than the growth: stable, but inside a stop band a mode still cannot be normalized (half-integer
  # resonance; sum resonance with both planes damped equally)
  for K in (planes(-0.99*[1.001 0; 0 1/1.001], 0.98*rot(1.1)), 0.99*resonance(1.001, 0.4))
    @test maximum(abs, NNF.mat_eigen(T*K/T; error_unstable=false).values) < 1
    @test_throws "cannot be normalized" normal(map_(K))
  end
  # planes on the sum resonance, coupled by a skew quadrupole: with unequal damping it can
  skew = [1.0 0 0 0; 0 1 2e-3 0; 0 0 1 0; 2e-3 0 0 1]*planes(rot(0.4), rot(-0.4))
  I2 = [1.0 0; 0 1]
  K = planes(0.998*I2, 0.998*I2)*skew
  @test maximum(abs, NNF.mat_eigen(T*K/T; error_unstable=false).values) < 1
  @test_throws "cannot be normalized" normal(map_(K))
  K = planes(0.998*I2, 0.996*I2)*skew
  @test maximum(abs, NNF.mat_eigen(T*K/T; error_unstable=false).values) < 1
  a = jacobian(normal(map_(K)))
  R = a\(T*K/T)*a # two damped rotations
  @test norm(R[1:2, 3:4]) + norm(R[3:4, 1:2]) < 1e-12
  F = NNF.mat_eigen(T*resonance(5.0, 1.5)/T; error_unstable=false)
  @test all(v -> abs(v'*S*v) < 1e-12, eachcol(F.vectors))
end

@testset "factorise: a0 as in FPP" begin
  # Coasting beam with dispersion, a with a constant part (closed orbit): a0 has all of the timelike variable that depends
  # only on δ, nothing of it is left for a1. FPP's c_full_factorise of the same a gives the numbers below
  d = Descriptor(6, 3)
  z = vars(d)
  r(t, a, b) = (cos(t)*a + sin(t)*b, -sin(t)*a + cos(t)*b)
  H = 0.1*z[1]^3 - 0.2*z[1]*z[3]^2 + 0.1*z[6]*z[1]^2 + 0.3*z[1]*z[6] + 0.4*z[1]*z[6]^2 + 0.2*z[2]*z[6]^2 + 0.05*z[3]*z[6]^2
  D(i) = TI.deriv(H, i)
  kick = exp(VectorField(v=[-D(2), D(1), -D(4), D(3), -D(6)]), DAMap(v=z, nv=5))
  a = normal(kick ∘ DAMap(v=[r(2pi*0.29, z[1], z[2])..., r(2pi*0.37, z[3], z[4])..., z[5]+0.1*z[6], z[6]], nv=5))
  for x0 in (zeros(5), [0.3, 0.2, 0.1, -0.1, 0.0])
    foreach(i -> TI.seti!(a.v[i], x0[i], 0), 1:5)
    f = factorise(a)
    δpart(t) = [TI.getm(t, [0, 0, 0, 0, 0, k]) for k in 0:3]
    @test norm(δpart(f.a0.v[5]) - [0, 0.065094422003, 0.024025180558, 0]) < 1e-11
    @test norm(δpart(f.a1.v[5])) < 1e-14
    @test maximum(TI.norm_tps, (f.a0 ∘ f.a1 ∘ f.a2 - a).v[1:5]) < 1e-14
  end
  # The stochastic matrix is in a2 only (it was in a0 too, and twice in the product)
  y = vars(Descriptor(4, 2))
  s = [0.1 0.02 0 0; 0.02 0.3 0 0; 0 0 0.2 0; 0 0 0 0.05]
  a = DAMap(v=[1.2*y[1], 0.3*y[1]+y[2]/1.2, y[3], y[4]+0.1*y[1]^2], nv=4, s=s)
  f = factorise(a; damping=false)
  @test iszero(f.a0.s) && iszero(f.a1.s)
  @test norm((f.a0 ∘ f.a1 ∘ f.a2).s - s) < 1e-15
end

@testset "Comparison with FPP" begin

    tol = 1e-12

    # Normal form -------------------------------------
    # 1D all pseudo-harmonic oscillators order 3
    m = read_fpp_map("order2/test.map",spin=false)
    r_fpp = read_fpp_map("order2/R.map",spin=false)
    c = c_map(m)
    a = normal(m)
    @test norm(inv(c)∘inv(a)∘m∘a∘c - r_fpp) < tol

    # 1D all pseudo-harmonic oscillators order 10
    m = read_fpp_map("order10/test.map",spin=false)
    r_fpp = read_fpp_map("order10/R.map",spin=false)
    c = c_map(m)
    a = normal(m)
    @test norm(inv(c)∘inv(a)∘m∘a∘c - r_fpp) < tol

    # 2D all pseudo-harmonic oscillators order 6
    m = read_fpp_map("order6var4/test.map",spin=false)
    r_fpp = read_fpp_map("order6var4/R.map",spin=false)
    c = c_map(m)
    a = normal(m)
    @test norm(inv(c)∘inv(a)∘m∘a∘c - r_fpp) < 2e-8

    # 3D coasting last plane order 3
    m = read_fpp_map("coast/test.map",spin=false,coast=true)
    r_fpp = read_fpp_map("coast/R.map",spin=false,coast=true)
    c = c_map(m)
    a = normal(m)
    @test norm(inv(c)∘inv(a)∘m∘a∘c - r_fpp) < tol

    # Equilibrium moments -----------------------------
    Σ_fpp = [ 0.3799021729309453E-03   0.6751391708793735E-04   0.5210559309521585E-04   0.5356022290151431E-04   0.7855831912608747E-04   0.2787256761813361E-04;
              0.6751391708793728E-04   0.1198436499688306E-03   0.2355446920731669E-05   0.2584036833779584E-04   0.4495800939032602E-04  -0.5279019399759065E-05;
              0.5210559309521584E-04   0.2355446920731667E-05   0.9446395990088929E-04   0.6887819755086758E-04   0.1212047267833650E-03   0.1627981838787403E-03;
              0.5356022290151429E-04   0.2584036833779585E-04   0.6887819755086762E-04   0.2881897937276110E-03   0.8460461412432578E-04  -0.8485345202908079E-05;
              0.7855831912608744E-04   0.4495800939032603E-04   0.1212047267833649E-03   0.8460461412432579E-04   0.1116532341434929E-03   0.9345624000572918E-04;
              0.2787256761813363E-04  -0.5279019399759087E-05   0.1627981838787403E-03  -0.8485345202908038E-05   0.9345624000572919E-04   0.2503415143184575E-03]
    m = read_fpp_map("radiation/test.map",spin=false)
    r_fpp = read_fpp_map("radiation/R.map",spin=false)
    c = c_map(m)
    a = normal(m)
    @test norm(inv(c) ∘ inv(a) ∘ m ∘ a ∘ c - r_fpp) < 1e-9
    Σ = equilibrium_moments(m,a)
    @test norm(Σ - Σ_fpp) < tol

    # factorise -----------------------------
    # 3D all pseudo harmonic oscillators
    a = read_fpp_map("factorize1/a.map")
    a0_fpp = read_fpp_map("factorize1/a0.map")
    a1_fpp = read_fpp_map("factorize1/a1.map")
    a2_fpp = read_fpp_map("factorize1/a2.map")
    
    as, a0, a1, a2 = factorise(a)
    @test norm(a0-a0_fpp) < tol
    @test norm(a1-a1_fpp) < tol
    @test norm(a2-a2_fpp) < tol
    @test norm(factorise_a0(a) - factorise(a).a0) == 0 # (the first factor alone)

    # 3D coasting beam
    a = read_fpp_map("factorize2/a.map",coast=true,spin=true)
    as_fpp = read_fpp_map("factorize2/as.map",coast=true,spin=true)
    a0_fpp = read_fpp_map("factorize2/a0.map",coast=true,spin=true)
    a1_fpp = read_fpp_map("factorize2/a1.map",coast=true,spin=true)
    a2_fpp = read_fpp_map("factorize2/a2.map",coast=true,spin=true)
    
    as, a0, a1, a2 = factorise(a)
    @test norm(a0-a0_fpp) < tol
    @test norm(a1-a1_fpp) < tol
    @test norm(a2-a2_fpp) < tol
    @test norm(as-as_fpp) < tol
    @test norm(factorise_a0(a) - factorise(a).a0) == 0

    # Spin resonance  (Q_y - Q_s resonance)
    # WHEN LEAVING RESONANCES IN THE MAP, the PHASE of the normal 
    # form will affect things with the spin. Therefore we need to 
    # make sure a and a_fpp are in the same phase
    m = read_fpp_map("spin1/test.map")
    a_fpp = include("spin1/a.jl")
    r_fpp = read_fpp_map("spin1/R.map")
    c = c_map(m)
    a = normal(m,res=[0; 1], spin_res=[-1])
    @test norm(TI.norm_tps.((inv(c) ∘ inv(a) ∘ m ∘ a ∘ c).v .- r_fpp.v)) < 4e-9

    R_rot = jacobian(a, NonlinearNormalForm.HVARS)\jacobian(a_fpp, NonlinearNormalForm.HVARS)    
    r_rot = one(a_fpp)
    NonlinearNormalForm.setray!(r_rot.v, v_matrix=R_rot)
    a = a ∘ r_rot
    NonlinearNormalForm.setscalar!(a, 0) # bc FPP doesn't handle consistently
    @test norm(a - a_fpp) < 2e-7

    # Canonization with damping
    m = real(read_fpp_map("canonize_rad2/test.map", spin=false, stochastic=false));
    a_fpp = real(read_fpp_map("canonize_rad2/a.map", spin=false, stochastic=false));
    ac_norad_fpp = real(read_fpp_map("canonize_rad2/ac_norad.map", spin=false, stochastic=false));
    ac_fpp = real(read_fpp_map("canonize_rad2/ac.map", spin=false, stochastic=false));

    a = normal(m);
    ac_norad = a ∘ inv(factorise(a, canonise=0).r)
    @test norm(NNF.jacobian(ac_norad - ac_norad_fpp)) < 1e-12

    damp = zeros(3)
    ac = ac_norad ∘ inv(factorise(ac_norad; canonise=0, damping=true, damp=damp).r)
    @test norm(damp - [  7.0794145850303742E-009 ,  3.2927211731860217E-007 ,  5.5985424078986008E-007]) < 1e-12
    @test norm(NNF.jacobian(ac-ac_fpp)) < 1e-12

    # ADST
    m = read_fpp_map("adst/test.map",coast=true)
    a = normal(m)
    c = c_map(a)
    r = inv(c) ∘ inv(a) ∘ m ∘ a ∘ c
    adst = -atan(real(r.q.q2), real(r.q.q0))/pi
    include("adst/adst.jl")
    @test TI.norm_tps(adst-adst_fpp) < 1e-9

    # Full canonise with coasting, parameters, no spin yet, no damping
    a = real(read_fpp_map("full_canonize/a.map",coast=true,spin=false))
    a0_fpp = real(read_fpp_map("full_canonize/a0.map",coast=true,spin=false))
    a1_fpp = real(read_fpp_map("full_canonize/a1.map",coast=true,spin=false))
    a2_fpp = real(read_fpp_map("full_canonize/a2.map",coast=true,spin=false))
    r_fpp = real(read_fpp_map("full_canonize/rot.map",coast=true,spin=false))
    phase_fpp = include("full_canonize/phase.jl")

    phase = [zero(a.v[1]),zero(a.v[1]),zero(a.v[1])]
    f = factorise(a; canonise=2, phase=phase)
    @test norm(f.a0 - a0_fpp) < 2e-7
    @test norm(f.a1 - a1_fpp) < 2e-7
    @test norm(f.a2 - a2_fpp) < 2e-7
    @test norm(f.a - a0_fpp∘a1_fpp∘a2_fpp) < 2e-7
    @test norm(f.r - r_fpp) < 2e-7
    @test norm(TI.norm_tps.(phase-phase_fpp)) < 2e-7
end

