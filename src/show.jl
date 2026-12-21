# A map: its fields, the TPSs as the TPSA package shows them
function show(io::IO, mime::MIME"text/plain", m::TaylorMap)
  println(io, typeof(m), ":")
  println(io, "Reference orbit v0:")
  show(io, mime, m.v0)
  println(io)
  if iscoasting(m)
    println(io, "Last plane coasting: differential ", nvars(m)+1, " (energy-like) is a parameter")
  end
  println(io, "Orbital ray v:")
  show(io, mime, m.v)
  if !isnothing(m.q)
    println(io)
    println(io, "Spin q:")
    show(io, mime, m.q)
  end
  if !isnothing(m.s)
    println(io)
    println(io, "Stochastic envelope s:")
    show(io, mime, m.s)
  end
end
