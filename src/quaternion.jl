"""
    Quaternion(q0, q1, q2, q3)
    Quaternion(q)

The quaternion `q0 + q1*i + q2*j + q3*k`, of numbers or of truncated power series. `q` is a vector of 
the four components. As a unit quaternion it is the rotation of a spin vector `n`: `q*Quaternion(0, n...)*inv(q)`.

It can be indexed (`q[1]` is `q0`) and iterated over its components, and has `+`, `-`, `*`, `/`, `inv`, 
`norm`, `exp`, `zero` and `one`.
"""
struct Quaternion{T}
  q0::T
  q1::T
  q2::T
  q3::T
end
Quaternion(q0, q1, q2, q3) =
  Quaternion{promote_type(typeof(q0), typeof(q1), typeof(q2), typeof(q3))}(q0, q1, q2, q3)
Quaternion(q::AbstractVector) = Quaternion(q...)

convert(::Type{Quaternion{T}}, q::Quaternion) where {T} = Quaternion{T}(q...)

# A collection of its four components (also in broadcasts, whose result is a Vector)
Base.eltype(::Type{Quaternion{T}}) where {T} = T
Base.length(::Quaternion) = 4
Base.getindex(q::Quaternion, i::Integer) = getfield(q, i)
Base.iterate(q::Quaternion, i=1) = i > 4 ? nothing : (q[i], i + 1)
Base.broadcastable(q::Quaternion) = collect(q)

# The vector part
vect(q::Quaternion) = SVector(q.q1, q.q2, q.q3)

# TO-DO: use MQuaternion (mutable quaternion) when ready
function TI.compose!(q::Quaternion, q1::Quaternion, m1::AbstractArray)
  qt = MVector(q.q0, q.q1, q.q2, q.q3)
  q1 = MVector(q1.q0, q1.q1, q1.q2, q1.q3)
  TI.compose!(qt, q1, m1)
  return q
end

function mul!(q::Quaternion, q1::Quaternion, q2::Quaternion)
  @assert !(q === q1) && !(q === q2) "Aliasing q with q1 or q2 not allowed!"
  TI.is_tps(eltype(q)) isa TI.IsTPS || error("mul! only works on TPS types supported by TPSAInterface.jl!")
  TI.@FastTPSA! begin
    q.q0 = q1.q0 * q2.q0 - q1.q1 * q2.q1 - q1.q2 * q2.q2 - q1.q3 * q2.q3
    q.q1 = q1.q0 * q2.q1 + q1.q1 * q2.q0 + q1.q2 * q2.q3 - q1.q3 * q2.q2
    q.q2 = q1.q0 * q2.q2 - q1.q1 * q2.q3 + q1.q2 * q2.q0 + q1.q3 * q2.q1
    q.q3 = q1.q0 * q2.q3 + q1.q1 * q2.q2 - q1.q2 * q2.q1 + q1.q3 * q2.q0
  end
  return q
end

function inv!(q::Quaternion, q1::Quaternion)
  @assert !(q === q1) "Aliasing q with q1 not allowed!"
  TI.is_tps(eltype(q)) isa TI.IsTPS || error("inv! only works on TPS types supported by TPSAInterface.jl!")
  TI.@FastTPSA! begin
    q.q0 = q1.q0 * q1.q0 + q1.q1 * q1.q1 + q1.q2 * q1.q2 + q1.q3 * q1.q3
    q.q1 = -q1.q1/q.q0
    q.q2 = -q1.q2/q.q0
    q.q3 = -q1.q3/q.q0
    q.q0 = q1.q0/q.q0
  end
  return
end

# With the temporaries of the TPSA package for TPSs
function *(q1::Quaternion, q2::Quaternion)
  TI.@FastTPSA begin
    qf0 = q1.q0 * q2.q0 - q1.q1 * q2.q1 - q1.q2 * q2.q2 - q1.q3 * q2.q3
    qf1 = q1.q0 * q2.q1 + q1.q1 * q2.q0 + q1.q2 * q2.q3 - q1.q3 * q2.q2
    qf2 = q1.q0 * q2.q2 - q1.q1 * q2.q3 + q1.q2 * q2.q0 + q1.q3 * q2.q1
    qf3 = q1.q0 * q2.q3 + q1.q1 * q2.q2 - q1.q2 * q2.q1 + q1.q3 * q2.q0
  end
  return Quaternion(qf0, qf1, qf2, qf3)
end

function inv(q1::Quaternion)
  TI.@FastTPSA begin
    qf0 = q1.q0 * q1.q0 + q1.q1 * q1.q1 + q1.q2 * q1.q2 + q1.q3 * q1.q3
    qf1 = -q1.q1/qf0
    qf2 = -q1.q2/qf0
    qf3 = -q1.q3/qf0
  end
  TI.@FastTPSA! qf0 = q1.q0/qf0
  return Quaternion(qf0, qf1, qf2, qf3)
end

+(q1::Quaternion, q2::Quaternion) = Quaternion(q1.q0 + q2.q0, q1.q1 + q2.q1, q1.q2 + q2.q2, q1.q3 + q2.q3)
-(q1::Quaternion, q2::Quaternion) = Quaternion(q1.q0 - q2.q0, q1.q1 - q2.q1, q1.q2 - q2.q2, q1.q3 - q2.q3)
-(q::Quaternion) = Quaternion(-q.q0, -q.q1, -q.q2, -q.q3)
*(a::Number, q::Quaternion) = Quaternion(a*q.q0, a*q.q1, a*q.q2, a*q.q3)
*(q::Quaternion, a::Number) = a*q
/(q::Quaternion, a::Number) = Quaternion(q.q0/a, q.q1/a, q.q2/a, q.q3/a)
==(q1::Quaternion, q2::Quaternion) = all(q1[i] == q2[i] for i in 1:4)
Base.hash(q::Quaternion, h::UInt) = hash((q...,), h)
Base.isapprox(q1::Quaternion, q2::Quaternion; kw...) = all(isapprox(q1[i], q2[i]; kw...) for i in 1:4)

norm(q1::Quaternion) = TI.@FastTPSA sqrt(q1.q0^2 + q1.q1^2 + q1.q2^2 + q1.q3^2)

# (from the components: the type of a TPS may not tell its TPSA)
zero(q1::Quaternion) = Quaternion(zero(q1.q0), zero(q1.q1), zero(q1.q2), zero(q1.q3))
one(q1::Quaternion) = Quaternion(one(q1.q0), zero(q1.q1), zero(q1.q2), zero(q1.q3))

# Its components q0, q1, q2, q3 as the TPSA package shows several TPSs together (that is by a vector of 
# them; without its first line "4-element Vector": a quaternion is not a vector)
function show(io::IO, q::Quaternion)
  v = collect(q)
  println(io, typeof(q), " (q0, q1, q2, q3):")
  print(io, chopprefix(sprint(show, v; context=io), summary(v)*":\n"))
end

function show(io::IO, mime::MIME"text/plain", q::Quaternion)
  v = collect(q)
  println(io, typeof(q), " (q0, q1, q2, q3):")
  print(io, chopprefix(sprint(show, mime, v; context=io), summary(v)*":\n"))
end

# TO-DO: Optimize
function exp(q1::Quaternion)
  nmax = 100
  nrm_min1 = 1e-9
  nrm_min2 = 100*eps(Float64)*4
  nrm_ =Inf
  conv = false
  slow = false

  q_out = one(q1) 
  q = one(q1)
  for j in 1:nmax
    q = q*q1/j
    q_out += q

    nrm = norm(TI.norm_tps(q.q0) + TI.norm_tps(q.q1) + TI.norm_tps(q.q2) + TI.norm_tps(q.q3))
    if nrm <= nrm_min2 || conv && nrm >= nrm_ # done
      if slow
        @warn "exp! slow convergence: required n = $(j) iterations"
      end
      return q_out
    end

    if nrm <= nrm_min1 # convergence reached just refine a bit
      conv = true
    end
    nrm_ = nrm
  end
  @warn "exp convergence not reached for $nmax iterations"
  return 
end

"""
    _log_quaternion_factor(q) -> h

Returns the factor `h` of the logarithm of the unit quaternion `q` of TPSs. With `q = (c, v)`, `c` the
scalar part and `v` the vector part `(q1, q2, q3)`, the logarithm is `(0, h*v)`, i.e.
`exp(Quaternion(0, h*q1, h*q2, h*q3)) = q`.

For example, a rotation of the spin by an angle `θ` around the vertical axis is
`q = (cos(θ/2), 0, sin(θ/2), 0)`. Its logarithm is `(0, 0, θ/2, 0)`, so `h = (θ/2)/sin(θ/2)`.

In general `h = atan(|v|, c)/|v|`. This is not computed directly, because `|v|` (a square root) has no
Taylor series where `v = 0` on the orbit. Instead:
1. The angle is halved until it is small: `q^(1/2) = (1 + q)/|1 + q|`, and `log(q) = 2*log(q^(1/2))`.
2. With `t = |v|²/c² = tan²(θ/2)` of the halved angle, `h = (1 - t/3 + t²/5 - ...)/c`, the series of
   `atan(√t)/√t`.

The angle `θ` is taken from 0 to 2π. A rotation by 2π (`q = -1`) is an error: every axis fits, so the
logarithm is not defined.
"""
function _log_quaternion_factor(q)
  c = q.q0
  TI.@FastTPSA s = q.q1^2 + q.q2^2 + q.q3^2
  f = one(c)
  n = 0
  # until tan(θ/2)² = |v|²/c² < 0.01 (θ/2 <= π: 5 halvings are enough, tan(π/32)² < 0.01; 6 if |q| != 1)
  while !(real(TI.scalar(c)) > 0 && 0 <= real(TI.scalar(s)) < 0.01*real(TI.scalar(c))^2)
    TI.@FastTPSA nrm = (1 + c)^2 + s # (|1 + q|²)
    # (|1 + q| = 0 up to rounding errors: q = -1)
    (n == 6 || real(TI.scalar(nrm)) < 1e-14) && error("The logarithm of the quaternion is not defined (angle 2π)")
    n += 1
    TI.@FastTPSA! nrm = sqrt(nrm)
    TI.@FastTPSA! f = f*2/nrm
    TI.@FastTPSA c = (1 + c)/nrm
    TI.@FastTPSA! s = s/nrm^2
  end
  TI.@FastTPSA t = s/c^2
  term = one(t)
  h = one(t)
  for j in 1:1000
    TI.@FastTPSA! term = -term*t
    TI.@FastTPSA! h = h + term/(2*j+1)
    TI.norm_tps(term) <= eps(real(TI.scalar(h)))*TI.norm_tps(h) && return TI.@FastTPSA f*h/c
  end
  error("No convergence of the logarithm of the quaternion")
end
