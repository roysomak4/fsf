# igv-reports 1.8.0: fusion report template

`fusion_template.html` is igv-reports 1.8.0's `igv_reports/templates/fusion_template.html`,
unchanged (MIT License, see `LICENSE.md`). `fsf fi-html` embeds it at build time
(`cmake/embed_file.cmake`) and fills it as `create_report --type fusion` does, so FusionInspector's
`finspector.fusion_inspector_web.html` no longer needs Python, pysam or igv-reports.
