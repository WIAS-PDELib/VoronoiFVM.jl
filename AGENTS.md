# General rules
- Keep maintaining a changelog following  [Keep a Changelog](https://keepachangelog.com/) with  ISO 8601 dates
- Changelog entries should be short and concise
- Ignore what is the QUARRY file and the quarry subdirectory unless told otherwise
- Please prefix commits with your model name in square brackets. Always re-check model name before using it. User may switch models within one session
- Please mention human interactions (e.g. reverting/correcting some of you proposals, additional prompts)which you encountered in commit messages and PR descriptions. But be terse on this
- Sign PR descriptions by your model name
- Never make symlinks

# Project description

## Aim
VoronoiFVM.jl is a finite volume solver for coupled PDE systems. It should be well maintained, and improved
in a non-breaking way, unless explicitly required. Besides features to be added on demand, documentation needs to improve, 
and examples need to be made more coherent. 

# Julia rules

## Julia code organization
- Adhere to the DRY (don't repeat yourself) principle. If code patterns repeat, put them into functions and move  them to a common place in the package source directory. 

## Julia formatting
- Use runic formatting. Runic is installed as julia app
- Invoke the standalone `runic` binary on PATH (or `julia -m Runic`)
- Use `runic -i file.jl` to format in place, `runic -c file.jl` to just check
  (nonzero exit if unformatted), `runic -d` to show a diff

## Julia execution
- Use the Kaimon MCP tools for Julia work, not `julia -e ...`:
  `ex` (code goes in `e`, `q=false` prints), `run_tests`,
  `search_methods`/`type_info`, `pkg_add` for dependencies.
- If no session is connected: ask the maintainer to choose between `start_session(project_path=<project root>` 
  and a KaimonGate supported session in the Julia REPL of the the maintainer 
- Rely on Revise.jl in the Julia sessions - use `includet` or `using` to load code.
- The examples in `examples/` are standalone modules, they can be run e.g. by `using Examplexxx; Examplexxx.main()`
  verify correctness on small sizes first, full-size runs are for benchmarking.
