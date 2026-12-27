---
name: et-instrument-domain-development
description: Develop and qualify ET-Instrument interfaces and domain functionality.
---

# Domain development

Einstein Telescope instrument response, noise and sensitivity models.

Read SPECIFICATIONS.md and ARCHITECTURE.md. Identify the interface and fixture affected by the task, implement the smallest complete change, test valid inputs and invalid boundaries, then document numerical or resource evidence when relevant. Run the repository checks in AGENTS.md.

## Domain workflow

Own ET detector geometry, response, channel combinations, instrument noise, seismic/Newtonian coupling and sensitivity curves. Keep inference algorithms outside the instrument library.

Use the implementation checkpoint in TODO.md and its acceptance evidence in DEV_PLAN.md. Establish a minimal independent fixture, then implement the selected capability. For computational changes, measure precision, memory and runtime on representative inputs. Keep documentation and test status synchronized.
