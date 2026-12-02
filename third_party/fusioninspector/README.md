# FusionInspector 2.10.0: report track configuration

`tracks.json` is FusionInspector 2.10.0's `util/fusion_html_meta/tracks.json` (as shipped in
STAR-Fusion v1.15.1), unchanged; BSD 3-clause license, see `LICENSE.txt`. `fsf inspect` embeds it
at build time (`cmake/embed_file.cmake`) and writes it to `IGV_inputs/tracks.json` as
FusionInspector's `cp_tracks_json.ok` step does.
