#=

Special quaternion routines for NonlinearNormalForm

=#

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

# Quaternions of TPSs: with the temporaries of the TPSA package, and zero, one with the TPSA of q1
function *(q1::Quaternion{<:TI.AbstractTPS}, q2::Quaternion{<:TI.AbstractTPS})
  TI.@FastTPSA begin
    qf0 = q1.q0 * q2.q0 - q1.q1 * q2.q1 - q1.q2 * q2.q2 - q1.q3 * q2.q3
    qf1 = q1.q0 * q2.q1 + q1.q1 * q2.q0 + q1.q2 * q2.q3 - q1.q3 * q2.q2
    qf2 = q1.q0 * q2.q2 - q1.q1 * q2.q3 + q1.q2 * q2.q0 + q1.q3 * q2.q1
    qf3 = q1.q0 * q2.q3 + q1.q1 * q2.q2 - q1.q2 * q2.q1 + q1.q3 * q2.q0
  end
  return Quaternion(qf0, qf1, qf2, qf3)
end

norm(q1::Quaternion{<:TI.AbstractTPS}) = TI.@FastTPSA sqrt(q1.q0^2 + q1.q1^2 + q1.q2^2 + q1.q3^2)

function inv(q1::Quaternion{<:TI.AbstractTPS})
  TI.@FastTPSA begin
    qf0 = q1.q0 * q1.q0 + q1.q1 * q1.q1 + q1.q2 * q1.q2 + q1.q3 * q1.q3
    qf1 = -q1.q1/qf0
    qf2 = -q1.q2/qf0
    qf3 = -q1.q3/qf0
  end
  TI.@FastTPSA! qf0 = q1.q0/qf0
  return Quaternion(qf0, qf1, qf2, qf3)
end

zero(q1::Quaternion{<:TI.AbstractTPS}) = Quaternion(zero(q1.q0), zero(q1.q1), zero(q1.q2), zero(q1.q3))
one(q1::Quaternion{<:TI.AbstractTPS}) = Quaternion(one(q1.q0), zero(q1.q1), zero(q1.q2), zero(q1.q3))

# Its components q0, q1, q2, q3 as the TPSA package shows a vector of TPSs
function show(io::IO, q::Quaternion{<:TI.AbstractTPS})
  println(io, typeof(q), " (q0, q1, q2, q3):")
  show(io, collect(q))
end

function show(io::IO, mime::MIME"text/plain", q::Quaternion{<:TI.AbstractTPS})
  println(io, typeof(q), " (q0, q1, q2, q3):")
  show_rest(io, mime, collect(q), 1)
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
