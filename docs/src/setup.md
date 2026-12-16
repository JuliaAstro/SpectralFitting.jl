# Set up SpectralFitting in VS Code or VSCodium

Use a folder of its own for your analysis so Julia records the packages it
needs in that folder's `Project.toml` and `Manifest.toml`.

## Install Julia and choose an editor

1. Install [Julia](https://www.julialang.org/downloads/index.html) for your
   platform. Open a new terminal and check that `julia --version` prints the
   version you intend to use.
2. Install [VS Code](https://code.visualstudio.com/download) or
   [VSCodium](https://vscodium.com/install). In the editor's Extensions view,
   install **Julia** (`julialang.language-julia`). The extension is listed in
   the [VS Code Marketplace](https://marketplace.visualstudio.com/items?itemName=julialang.language-julia)
   for VS Code and [Open VSX](https://open-vsx.org/extension/julialang/language-julia)
   for VSCodium. The built-in Julia syntax highlighting alone does not provide
   the Julia REPL commands.
3. Open a new folder for your analysis. In the Command Palette, choose
   **Julia: Start REPL**. If the editor cannot find Julia, use the
   [extension setup guide](https://www.julia-vscode.org/docs/stable/setup/) to
   set `julia.executablePath` to your Julia executable, then start the REPL again.

## Create the project and load SpectralFitting

In the Julia REPL, check that `pwd()` is the analysis folder you opened. Activate
that folder rather than adding packages to the default Julia environment:

```julia
import Pkg
Pkg.activate(".")
```

SpectralFitting is available from the University of Bristol's AstroRegistry.
Julia stores [registries](https://pkgdocs.julialang.org/v1/registries/) in your
depot, so they can be reused across projects. Check it with `Pkg.Registry.status()` and add any of these
registries that are missing:

```julia
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(url="https://github.com/astro-group-bristol/AstroRegistry"))
```

Then install the package in this project and check that it loads:

```julia
Pkg.add("SpectralFitting")
using SpectralFitting
```

When reopening this folder, use the
[Julia env picker](https://www.julia-vscode.org/docs/stable/userguide/env/)
to select the project before starting the REPL. If Julia reports that
SpectralFitting is not installed, check that `Base.active_project()` points to
your analysis folder's `Project.toml`. If it points elsewhere, select the
analysis project in the editor and restart the REPL.

Once the package loads, continue with the
[modelling and fitting guide](examples/sherpa-example.md) or the
[Walkthrough](walkthrough.md). Examples that import `XSPECModels` need the
[extra XSPEC package](models/xspec-models.md).
