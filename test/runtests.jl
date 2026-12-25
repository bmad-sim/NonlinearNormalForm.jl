using NonlinearNormalForm
using NonlinearNormalForm: NonlinearNormalForm as NNF
using TPSAInterface
using TPSAInterface: TPSAInterface as TI
using Test, GTPSA

include("readfpp.jl")

@testset "Composition and inversion" begin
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

    # Quaternions of TPSs (with @FastTPSA) against the generic methods of ReferenceFrameRotations
    q1 = Quaternion(1 + x[1], 0.2 + x[2], 0.3 + x[3]*k, -0.4 + x[4])
    q2 = Quaternion(0.5 + x[3], -0.2 + x[1]^2, 0.7 + x[2], 0.1 + k)
    rfr(f, args...) = invoke(f, Tuple{map(_->Quaternion, args)...}, args...)
    same(a, b) = all(i->TI.norm_tps(a[i]-b[i]) < tol, 1:4)
    q = zero(q1)
    NNF.mul!(q, q1, q2)
    @test same(q, rfr(*, q1, q2)) && same(q1*q2, rfr(*, q1, q2))
    NNF.inv!(q, q1)
    @test same(q, rfr(inv, q1)) && same(inv(q1), rfr(inv, q1))
    @test TI.norm_tps(norm(q1) - rfr(norm, q1)) < tol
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

@testset "Spin normal form on the closed orbit" begin
  # The spin part of a on the closed orbit (a function of the parameters), the vector e rotated by q
  orbitq(a) = Quaternion([TI.par(a.q[i], zeros(Int, NNF.nvars(a))) for i in 1:4]...)
  rotate(q, e) = (o = zero(q.q0); p = q*Quaternion(o, o+e[1], o+e[2], o+e[3])*inv(q); [p.q1, p.q2, p.q3])
  # l, n, m (the invariant frame field) on the closed orbit: x̂, ŷ, ẑ rotated by the spin part
  frame(a) = [rotate(orbitq(a), e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]

  # A flat ring whose closed orbit spin tune is an integer (40, with the energy dependence 40 δ): n0 = ŷ, nothing has to be
  # removed (it was NaN: acos gave a spin tune off by 1e-8 or 0). Without any rotation n0 is not defined
  let d = Descriptor(4, 3; np=1, po=3, to=3), x = vars(d), δ = TI.mono(d, 5), c = cos(0.7), s = sin(0.7)
    v = [c*x[1] + s*x[2], c*x[2] - s*x[1], 0.6*x[3] + 0.8*x[4], 0.6*x[4] - 0.8*x[3]]
    half = 40*pi*(1 + δ) + 0.05*x[1]
    for sgn in (1, -1) # (rounding errors of either sign on the orbit)
      a = normal(DAMap(v=v, q=[cos(half), 0*δ, sgn*sin(half), 0*δ], nv=4, np=1))
      n = frame(a)[2]
      @test abs(TI.scalar(n[2])) ≈ 1 && TI.norm_tps(n[1]) + TI.norm_tps(n[3]) < 1e-14
      @test norm(a) < 10
    end
    @test_throws "n0 is not defined" normal(DAMap(v=v, q=[sqrt(1 - x[1]^2/100), 0*δ, x[1]/10, 0*δ], nv=4, np=1))
  end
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
      phase = [zero(m.v[1]), zero(m.v[1])]
      factorise(m ∘ f.a; canonise=2, phase=phase)
      return [inv(m).v[1:4]; R.v[1:4]; quat(R); f.a.v[1:4]], phase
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
        # Phases come from the terms of the map of one order more: 0 if the TPSA does not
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

