# Shows x below `used` lines of the display: a limited io (as in the REPL) gives x the height left,
# less one line for a ⋮ after it. Returns the lines used then.
function show_rest(io::IO, mime, x, used)
  rows, cols = displaysize(io)
  str = chomp(sprint(show, mime, x; context=IOContext(io, :displaysize => (rows - used - 1, cols))))
  print(io, str)
  return used + count('\n', str) + 1
end

# A map: its fields, the TPSs as the TPSA package shows them
function show(io::IO, mime::MIME"text/plain", m::TaylorMap)
  # (no room for a further part: its title, its header and a few lines above the last 4 lines)
  full(used) = get(io, :limit, false) && used + 11 > displaysize(io)[1] && (print(io, "\n⋮"); true)
  println(io, typeof(m), ":")
  if iscoasting(m)
    println(io, "Last plane coasting: differential ", nvars(m)+1, " (energy-like) is a parameter")
  end
  println(io, "Reference orbit v0:")
  used = show_rest(io, mime, m.v0, 2 + iscoasting(m))
  full(used) && return
  println(io)
  println(io, "Orbital ray v:")
  used = show_rest(io, mime, m.v, used + 1)
  if !isnothing(m.q)
    full(used) && return
    println(io)
    println(io, "Spin q:")
    used = show_rest(io, mime, m.q, used + 1)
  end
  if !isnothing(m.s)
    full(used) && return
    println(io)
    println(io, "Stochastic envelope s:")
    show_rest(io, mime, m.s, used + 1)
  end
end
