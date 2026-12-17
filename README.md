# CRUSHIMA -- the CRUSH approach for DESHIMA chop-nod observations

This is software for the DESHIMA on-chip spectrometer instrument from TU Delft. The software was created by Attila Kov&aacute;cs (MPIfR) in collaboration with Stefanie Brackenhoff (TU Delft). It is currently in development. Use at your own risk.


## Dependencies and build

This repository contains only the source code, DESHIMA characterization resources, and the executable bash scripts. To use it, you must first compile the source, and place (or link) the dependent libraries into a `jar/` sub-directory.

Currently, the repository does not contain configuration for a build system (in the future, it may get a Maven build support). However, it does contain configuration for the Eclipse IDE, which can be used both to edit the code, and to build it efforlessly. As such, the current recommendation is for you to install Eclipse IDE.

Start up Eclipse, select `New...` in the `File` menu, then `Java Project` (under `Java`), navigate to the `deshima/` directory of this repo on your computer, and then click `Finish`.

###  Dependencies

The code depends on two Java libraries:

1. `jnum.jar` -- from the [attipaci/jnum](https://github.com/attipaci/jnum) repository. You can use `ant` to build the JAR, or else import it to Eclipse also and build it there. Once you have `jnum.jar`, copy it into a `jar/` directory inside your local copy of the `deshima/` repo.

2. `fits.jar` -- from the [nom-tam-fits](https://github.com/nom-tam-fits/nom-tam-fits) repository. Grab the latest release JAR, and copy it into the `jar/` subdirectory also. Then either rename it to `fits.jar`, or else create a symlink to it as `fits.jar`.

### Building

After installing the dependencies, you should make sure Eclipse finds the libraries, and does the build. Click on the `deshima` project in the `Project Explorer` sidebar on the left, and press `F5` to refresh the directory contents (or else right-click on the `deshima` project, and select `Refresh` from the menu).

After that, in the main directory of the repository (`deshima/`), and run:

```bash
 ./reduce
```

If all is well you should see a little help-screen on using the reduction tool. If you see errors instead, you may be missing one of the dependencies above, or perhaps you don't have Java installed...


------------------------------------------------------------------------------
(C) 2026 Attila Kov&aacute;cs
