# JuliaConnectoR's main.jl, starting the server from the CtsemRServer package
# (see its module docstring): the names main.jl leaves in `Main` -- `Pkg`,
# `Tables`, `RConnector`, and InteractiveUtils' exports -- bound the same way,
# so the R side, which asks `Main` for `RConnector` and checks `Tables`, finds
# what it would have. Arguments as main.jl's: port, port file, multiclient.
import Pkg
using CtsemRServer
const Tables = CtsemRServer.Tables
const RConnector = CtsemRServer.RConnector
using InteractiveUtils
# The file ctsem started this process with its output sent to. The server sends
# what Julia prints over the socket to R, and with it went what a crashing
# process prints on its way out, the signal and the stack it was in, to a
# reader that ended with the process. So once connected, ctsem points the C
# library's stderr back at the file (`.ctJuliaEnsureStarted()`): Julia's own
# `stderr`, and every message and warning with it, still goes to R.
const CTSEM_OUTPUT = Base.dup(RawFD(2))
RConnector.serve(parse(Int, ARGS[1]), portfile = ARGS[2],
   multiclient = (ARGS[3] == "t"))
