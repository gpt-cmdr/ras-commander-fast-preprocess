# Security policy

## Supported versions

ras-commander-fast-preprocess is experimental. Only the latest 0.1.x release receives fixes.

| Version | Supported |
|---|---|
| 0.1.x | Yes |
| Earlier internal builds | No |

## Reporting a vulnerability

Please do not open a public issue for a security problem. Report it privately through
GitHub's **Report a vulnerability** form on this repository (Security tab), or by email to
info@clbengineering.com with "ras-commander-fast-preprocess security" in the subject.

Include the version or commit, the command line, and a minimal input that reproduces the
problem, if you can share one. Do not send confidential model data; describe it instead.

We aim to acknowledge a report within five business days and to agree a disclosure date with
you before publishing a fix.

## Scope

The engine reads HEC-RAS geometry HDF files, terrain and land-classification rasters and
plain-text geometry, and writes new files; it never modifies its inputs. Reports of interest
include crashes, unbounded memory or CPU use, or out-of-bounds reads on malformed input files,
and any path where the engine writes outside the output location it was given.
