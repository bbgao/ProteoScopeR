# AI recommendation examples

`create_review_example.R` generates a synthetic evidence package with the actual
v1.0.0 schema, prompt, review ID and example response. It does not call an AI model.
Use the example generated for your own run when preparing an actual recommendation.

The two static JSON files illustrate validation with
`validate_ai_recommendations(response)` after parsing with
`jsonlite::fromJSON(path, simplifyVector = FALSE)`. The valid file has generic
template evidence and no run ID, so provenance warnings are expected. It is not
an analysis recommendation. The invalid file deliberately supplies an engine
as a scalar string instead of an array. With a configuration supplied, the
validator also restricts choices to those evaluated or retained in that run.

All AI content is advisory. Scientist rationale, sample handling and final
execution remain explicit. External sharing requires inspection of all exported
metadata and narrative text, even when pseudonymization is selected.
