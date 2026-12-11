# Sources and licensing

Machine-readable provenance is authoritative: `config/project.json`, `config/source_manifest.json`, `config/spatial_5min_manifest.json`, `config/locks/`, and generated acquisition/production reports. The source distribution contains no private WAPDA time series or raw scientific input archives.

| Input or method | Source |
|---|---|
| Discharge | WAPDA daily Indus at Besham Qila, station 34729801, 2005–2024 (user-provided unpublished dataset) |
| OGGM | Maussion et al. (2019), [OGGM](https://doi.org/10.5194/gmd-12-909-2019); version 1.6.3, L3/L4 ERA5 archives from the configured OGGM Bremen repository |
| RGI | [Randolph Glacier Inventory v6](https://doi.org/10.7265/4m1f-gd79), RGI 6.2 archive conventions |
| CWatM | Burek et al. (2020), [CWatM](https://doi.org/10.5194/gmd-13-3267-2020); source revision `5baaadd8c4379f4e82956b31c1d4b90d3ebf7e00` |
| Spatial maps | [CWatM legacy dataset](https://zenodo.org/records/3528097), pinned map sources in source and spatial manifests |
| ERA5 | Hersbach et al. (2020), [ERA5 reanalysis](https://doi.org/10.1002/qj.3803); ECMWF ARCO and CDS surface geopotential |
| Future forcing | Lange and Büchner, [ISIMIP3b bias-adjusted input](https://doi.org/10.48364/ISIMIP.842396.1); actual requested paths, member IDs and dates in acquisition receipts |
| Scenario framework | O'Neill et al. (2016), [ScenarioMIP](https://doi.org/10.5194/gmd-9-3461-2016) |
| Coupling precedent | Hanus et al. (2024), [OGGM–CWatM coupling](https://doi.org/10.5194/gmd-17-5123-2024) |
| Model evaluation | Nash and Sutcliffe (1970), [NSE](https://doi.org/10.1016/0022-1694(70)90255-6); Gupta et al. (2009), [KGE](https://doi.org/10.1016/j.jhydrol.2009.08.003) |

Upstream dataset and software licences apply independently of the project licence. Users must obtain lawful access to WAPDA and accept upstream dataset terms; the repository does not grant redistribution rights. The ISIMIP input is already bias-adjusted; the project adds its own ERA5 reconciliation, not an implementation of ISIMIP's original bias adjustment algorithm. No private observations, credentials, raw model outputs or upstream archives should be committed.
