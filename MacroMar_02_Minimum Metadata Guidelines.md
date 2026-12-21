# Minimum Metadata Guidelines (Draft)

Nov 19, 2026 · @Katie Lotterhos

## Acronyms

| Acronym | Meaning |
| --- | --- |
| ABNJ | Areas beyond national jurisdiction |
| ABS | Access and benefit-sharing |
| APHIS | Animal and Plant Health Inspection Service (USDA) |
| BBNJ | Biodiversity beyond national jurisdiction (the BBNJ Agreement, or "High Seas Treaty") |
| CITES | Convention on International Trade in Endangered Species of Wild Fauna and Flora |
| CO1 | Cytochrome c oxidase subunit 1 (a DNA barcode gene) |
| CTD | Conductivity, temperature and depth (oceanographic instrument) |
| DNA | Deoxyribonucleic acid |
| EEZ | Exclusive economic zone |
| ENVO | Environment Ontology |
| EU | European Union |
| EX, EW, CR, EN, VU, NT, LC, DD, NE | IUCN Red List categories: Extinct, Extinct in the Wild, Critically Endangered, Endangered, Vulnerable, Near Threatened, Least Concern, Data Deficient, Not Evaluated |
| GBIF | Global Biodiversity Information Facility |
| GPS | Global Positioning System |
| ID | Identifier |
| INSDC | International Nucleotide Sequence Database Collaboration |
| IRCC | Internationally recognized certificate of compliance |
| ISO | International Organization for Standardization |
| IUCN | International Union for Conservation of Nature |
| MAT | Mutually agreed terms |
| MIxS | Minimum Information about any (x) Sequence |
| MRGID | Marine Regions Geographic Identifier |
| MTA | Material transfer agreement |
| NA | Not available or not applicable (the project's missing-value code) |
| NAD83 | North American Datum of 1983 |
| NAVD88 | North American Vertical Datum of 1988 |
| PIC | Prior informed consent |
| UNCLOS | United Nations Convention on the Law of the Sea |
| URL | Uniform Resource Locator (web address) |
| US | United States |
| USDA | United States Department of Agriculture |
| USFWS | United States Fish and Wildlife Service |
| UTF-8 | Unicode Transformation Format, 8-bit (text encoding) |
| WGS84 | World Geodetic System 1984 |
| WoRMS | World Register of Marine Species |

## Purpose and scope

Every sample contributed to RepAdapt or MacroMar must come with one row of metadata in the project template, with all REQUIRED fields filled. These fields are the minimum we need to place each sample in space, time, taxonomy and sequencing batch, so that data from many groups can be combined in a single meta-analysis.

The template follows community standards wherever possible: most fields are [Darwin Core](https://dwc.tdwg.org/terms/) terms, environmental medium follows [MIxS](https://genomicsstandardsconsortium.github.io/mixs/), and habitat and medium terms should draw on [ENVO](https://github.com/EnvironmentOntology/envo/wiki/Using-ENVO-with-MIxS). Using these standards means your metadata can be reused and deposited (e.g., in GBIF or INSDC) without reformatting.

These guidelines apply to all samples, including museum specimens, lab cultures and samples collected years ago. Where a field cannot be filled for a historical sample, use the missing-value rules below rather than leaving the cell blank.

## General formatting rules

One row = one sequenced sample. Keep the column names and column order exactly as in the template, and do not add, merge or rename columns.

- **Required fields are never blank.** If a value is unknown or does not apply (e.g., depth for a terrestrial sample), enter `NA`. Recommended fields may be left empty.
- **Controlled vocabularies are case- and spelling-sensitive.** Copy values exactly from the template (e.g., `coordinates provided by collector`, `native`, `EN`).
- **Multiple values in one cell:** separate with a semicolon and a space (` ;  `), except where a field specifies otherwise. `locality` uses space–vertical bar–space (`|`), ordered from least to most specific; `localcontextsProjectID` uses `|`.
- **Numbers:** use a period as the decimal separator, no thousands separators, and no units in the cell (units are fixed by the field: decimal degrees, meters).
- **Dates:** year, month and day go in separate columns as numbers (`2024`, `07`, `15`). For a range, use a hyphen (`2023-2024`, `06-08`).
- **Text encoding:** save as UTF-8 so that characters such as the hybrid sign × and accented place names are preserved.
- **Consistency:** the same population, location or batch should be spelled identically in every row, since these values are used to group samples.

## Quick reference

21 of the 29 fields are REQUIRED (status as listed in the current template; see Open questions for a few that may need correcting).

| # | Field | Status | Format / allowed values | Example |
| --- | --- | --- | --- | --- |
| 1 | RepAdaptID\_or\_MacroMarID | Required | Project ID from the lookup sheet; combine both if you have both | RepAdapt001\_MacroMar-1009 |
| 2 | materialSampleID | Required | Unique, persistent text ID | MAB-2024-0137 |
| 3 | populationID | Required | Integer | 4 |
| 4 | scientificName | Required | Lowest determinable rank; × for hybrids | Mytilus edulis |
| 5 | scientificNameID | Required | GBIF or WoRMS link | WoRMS AphiaID URL |
| 6 | identificationRemarks | Recommended | Free text | Morphological identification |
| 7 | iucnRedListCategory | Required | EX, EW, CR, EN, VU, NT, LC, DD, NE | LC |
| 8 | Location | Required | Specific named place | Canoe Beach, Nahant MA |
| 9 | locality | Required | Broader names, least → most specific, `\|` separated | Atlantic Ocean \| Gulf of Maine \| Massachusetts Bay |
| 10 | country | Required | ISO 3166-1 alpha-2; ZZ unknown; XY high seas | US |
| 11 | georeferenceProtocol | Required | Controlled vocabulary (5 options) | coordinates provided by collector |
| 12 | decimalLatitude | Required | Decimal degrees, −90 to 90 | 42.4185 |
| 13 | decimalLongitude | Required | Decimal degrees, −180 to 180 | -70.9330 |
| 14 | geodeticDatum | Required | WGS84, NAD83, or unknown | WGS84 |
| 15 | coordinateUncertaintyInMeters | Required | Positive number, meters; never 0 | 30 |
| 16 | habitat | Required | Descriptors separated by ` ;  ` | marine; benthic; intertidal; rocky shore |
| 17 | yearCollected | Required | YYYY or YYYY-YYYY | 2024 |
| 18 | monthCollected | Recommended | MM or MM-MM | 07 |
| 19 | dayCollected | Recommended | DD or DD-DD | 15 |
| 20 | minimumDepthInMeters | Recommended | Meters; 0 for intertidal | 0 |
| 21 | maximumDepthInMeters | Required | Meters; 0 for intertidal | 0 |
| 22 | locationRemarks | Optional | Free text | Sampled at low tide |
| 23 | permitInformation | Required\* | Agency, permit ID or holder, date (MM-DD-YY); ` ;  ` separated | Department of Parks, 47976-LAND |
| 24 | localcontextsProjectID | Recommended | Local Contexts project ID(s), `\|` separated |  |
| 25 | batch\_ids | Required | ExtractionPlateN\_SequencingLaneN; NA until known; may be updated after submission | ExtractionPlate2\_SequencingLane3 |
| 26 | institutionCode | Required | Institution acronym(s), ` ;  ` separated | MCZ; NU |
| 27 | establishmentMeans | Recommended | Controlled vocabulary (10 options) | native |
| 28 | environmentalMedium | Required | ENVO environmental material term | sea water \[ENVO:00002149\] |
| 29 | occurrenceRemarks | Optional | Free text |  |

\*Permit information may be omitted only for historical samples where the permit record no longer exists; say so in `occurrenceRemarks`.

## Field-by-field guidance

### Identifiers

**RepAdaptID\_or\_MacroMarID** identifies your dataset within the project. Look it up in the linked project spreadsheet; if your project has both IDs, join them with an underscore (`RepAdapt001_MacroMar-1009`). Use the same value in every row of your submission.

**materialSampleID** must be unique across your whole submission and should match the sample name used in your sequence files, so metadata and reads can be joined without a lookup table. Prefer an ID that already exists elsewhere (museum catalog number, biobank ID) over a new one.

**populationID** is an integer grouping samples collected from the same place and time. It is used to correct for population structure, so assign it by sampling site rather than by sampling trip or field team.

### Taxonomy

**scientificName** is the name at the lowest rank you can confidently assign, without author or qualifiers such as "cf." or "aff." Put any uncertainty in `identificationRemarks` instead. Use the multiplication sign × for hybrids, not the letter x.

**scientificNameID** is the full URL of the name record in [GBIF](https://www.gbif.org/species/search) (terrestrial and freshwater taxa) or [WoRMS](https://www.marinespecies.org/aphia.php?p=search) (marine taxa).

**identificationRemarks** (recommended) describes how the identification was made and how confident it is, e.g., `Morphological identification` or `Barcode (CO1)`.

**iucnRedListCategory** uses the abbreviation from the [IUCN Red List](https://www.iucnredlist.org/). Enter `NE` if the species has not been assessed. This value also determines whether coordinates must be generalized (see Protecting sensitive locations).

### Location and georeferencing

**Location** is the most specific named place, e.g., `Canoe Beach, Nahant MA`. **locality** lists the broader geographic units containing it, from least to most specific, separated by `|`, e.g., `Atlantic Ocean | Gulf of Maine | Massachusetts Bay`.

**country** is the two-letter ISO 3166-1 code. Use `ZZ` for an unknown country and `XY` for the high seas.

The full list of valid codes, ready for a dropdown, is in Country codes.

**georeferenceProtocol** records where the coordinates came from. Choose one of: `coordinates provided by collector`, `coordinates estimated using Google Maps`, `coordinates estimated using GeoLocate`, `coordinates estimated using MarineRegions.org`, or `not recorded`.

**decimalLatitude** and **decimalLongitude** are in decimal degrees (not degrees–minutes–seconds), negative for south and west. Give at least four decimal places when known. Check for swapped latitude/longitude and missing minus signs before submitting.

**geodeticDatum** is `WGS84` for GPS devices and Google Maps. Use `NAD83` only if your device or source reports it, and `unknown` if you cannot tell.

**coordinateUncertaintyInMeters** is the radius, in meters, of the smallest circle that contains the true sampling location. Assume a minimum of 20 m for GPS coordinates. For coordinates estimated from a text description, use the size of the place described (e.g., the length of a beach). For generalized coordinates of protected species, use the uncertainty you introduced. Never enter 0.

**habitat** lists descriptors from general to specific, separated by ` ;  `, e.g., `marine; benthic; subtidal; rocky reef; hard substrate`. Prefer ENVO terms where one fits.

### Sampling date

**yearCollected** (required), **monthCollected** and **dayCollected** (recommended) give the date the sample was taken in the field. For museum specimens, use the original field collection date, not the date of tissue subsampling or sequencing. Use ranges (`2023-2024`) only when the exact date is not known.

### Depth

**minimumDepthInMeters** and **maximumDepthInMeters** give the depth at which the sample itself was collected, not the depth range of the species. Use `0` for both in the intertidal, and the same value in both for a single depth. For terrestrial and other non-aquatic samples, enter `NA`.

### Permits and data sovereignty

**permitInformation** lists each permitting agency, permit ID (or permit holder) and issue date (MM-DD-YY), with multiple permits separated by ` ;  `, e.g., `Department of Parks, 47976-LAND; Ministry of Natural Resources, Jane Doe 11-29-2001`. This is required unless the samples are historical and the permit record no longer exists.

**localcontextsProjectID** (recommended) is the ID of your [Local Contexts](https://localcontexts.org/) project, if samples were collected on Indigenous lands or waters or carry Traditional Knowledge or Biocultural Labels or Notices. Separate multiple IDs with `|`.

### Sequencing batch

**batch\_ids** records the extraction plate and sequencing lane(s) for each sample, e.g., `ExtractionPlate2_SequencingLane3`. Batch effects are common in sequencing data, and this field lets meta-analyses account for them. Batch information often changes after the first submission, for example when samples are re-extracted, re-sequenced or topped up on extra lanes. If extraction or sequencing has not happened yet, enter `NA`. When batch information changes, submit an updated metadata file with the new `batch_ids` values, keeping `materialSampleID` unchanged so rows can be matched, and note what changed in `occurrenceRemarks`. If a sample was sequenced on several lanes, list them, e.g., `ExtractionPlate2_SequencingLane3; ExtractionPlate2_SequencingLane4`.

### Provenance and environment

**institutionCode** is the acronym of the institution(s) or Indigenous group(s) holding custody of the sample or its data, separated by ` ;  `.

**establishmentMeans** (recommended) states whether the sampled individual reflects human influence. Choose one of: `native`, `nativeReintroduced`, `nativeEndemic`, `introduced`, `introducedAssistedColonisation`, `vagrant`, `captive`, `lab culture`, or `uncertain`.

**environmentalMedium** is the material immediately surrounding the sample when collected (e.g., sea water, sediment, soil), using a subclass of ENVO [environmental material](http://purl.obolibrary.org/obo/ENVO_00010483). Give the term name with its ID, e.g., `sea water [ENVO:00002149]`.

### Remarks

**locationRemarks** and **occurrenceRemarks** are optional free text for anything that does not fit elsewhere: tide state, unusual collection methods, coordinate generalization applied, or why a required field reads `NA`.

## Protecting sensitive locations

For protected species, submit generalized coordinates, never the true ones, and record how much precision was removed. The level of generalization follows the species' IUCN category or its national or regional listing (e.g., US Endangered Species Act, Canada's Species at Risk Act, state or provincial lists), whichever is stricter.

| IUCN category | Generalize coordinates by | Decimal places kept | coordinateUncertaintyInMeters |
| --- | --- | --- | --- |
| CR, EN | \~10 km | 1 (e.g., 42.4) | 10000 |
| VU | \~1 km | 2 (e.g., 42.42) | 1000 |
| NT, LC, DD, NE | none | as recorded | true uncertainty (min. 20) |

When generalizing:

- Apply the same generalization to latitude and longitude, and to every sample from the same site, so sites cannot be triangulated. You may also shift the rounded value by one unit (±0.1 or ±0.01) if needed; check that shifted marine points still fall at sea, and widen `coordinateUncertaintyInMeters` to cover the shift (about 25000 instead of 10000, and 2500 instead of 1000).
- Do not reveal the true location in `Location`, `locality` or the remarks fields; keep those at a similar spatial scale.
- Note in `locationRemarks` that coordinates were generalized and to what precision, e.g., `coordinates generalized to 0.1 degree for species protection`.
- Keep the true coordinates in your own records; the project may request them under a data-sharing agreement.

Contributors may generalize further for species at risk of collection, poaching or trade, even if they are listed as LC; explain the choice in `locationRemarks`.

One degree of latitude is about 111 km, so one decimal place corresponds to about 11 km and two to about 1.1 km. East–west distances shrink toward the poles, so these values are slightly conservative for longitude.

This approach follows GBIF guidance: Chapman AD (2020) *Current Best Practices for Generalizing Sensitive Species Occurrence Data*. Copenhagen: GBIF Secretariat. <https://doi.org/10.15468/doc-5jp4-5g10>

## Sampling international waters

Samples from outside a country's territorial sea carry extra legal and metadata obligations, which depend on which maritime zone they came from. Since 17 January 2026, collections from the high seas fall under the [BBNJ Agreement](https://www.lse.ac.uk/granthaminstitute/?p=86940) ("High Seas Treaty"), which requires notification and a standardized batch identifier for marine genetic resources collected there.

| Where the sample was collected | Main framework | What to record |
| --- | --- | --- |
| Territorial sea or EEZ of your own country | National permits | `country` = that country; permits in `permitInformation` |
| Territorial sea or EEZ of another country | UNCLOS Part XIII (coastal-state consent for marine scientific research); that country's access and benefit-sharing (Nagoya Protocol) rules where applicable | `country` = the coastal state; research consent, ABS permit and any internationally recognized certificate of compliance (IRCC) in `permitInformation` |
| High seas or deep seabed beyond national jurisdiction (ABNJ) | BBNJ Agreement, if the collecting institution's or vessel's state is a Party | `country` = `XY`; BBNJ standardized batch identifier (see below) |

### Before sampling

- Check the maritime boundary of each planned station using [Marine Regions](https://www.marineregions.org/) (EEZ and high-seas polygons), not just distance from shore.
- For another country's waters, request research consent through diplomatic channels well ahead of the cruise, and ask whether its ABS law covers genetic material or DNA sequences.
- For the high seas, check whether your country is a BBNJ Party. If so, the pre-collection notification goes to the BBNJ Clearing-House Mechanism [six months, or as early as possible, before collection](https://www.unsw.edu.au/news/2025/12/bbnj-batch-identifier-democratise-ocean-science), usually through your national focal point. The Clearing-House Mechanism then [automatically issues a "BBNJ" standardized batch identifier](https://www.un.org/bbnjagreement/sites/default/files/2025-07/20250718BBNJCHMFlowChart_0.pdf) for the collection.

### After sampling

- A post-collection notification, quoting the batch identifier, is due [as soon as available and no later than one year after collection](https://oceanexpert.net/downloadFile/61120), including where samples and data are deposited.
- Publications, patents and products using these samples or their sequences also trigger [notification to the Clearing-House Mechanism with the batch identifier](https://bbnj-mgr.fas.harvard.edu/publication-patents-commercialization). Carry the identifier into sequence-archive submissions (e.g., INSDC BioSample) so downstream users can find it.

### Metadata for samples from international waters

- **country:** use the coastal state's code for samples inside an EEZ, and `XY` only for areas beyond national jurisdiction.
- **Location and locality:** name the ocean region and, where relevant, the EEZ or high-seas area, e.g., `Atlantic Ocean | North Atlantic | Mid-Atlantic Ridge`. A Marine Regions MRGID can be added in `locationRemarks`.
- **Coordinates from a vessel:** use the ship's GPS fix at the time of collection. For trawls, dredges or tows, give the midpoint of the track, set `coordinateUncertaintyInMeters` to at least half the track length, and record start and end positions in `locationRemarks`.
- **Depth:** record the gear's actual sampling depth (e.g., from a CTD or net sensor), not the bottom depth, unless the sample is benthic.
- **permitInformation:** list research consent, ABS permits and IRCCs for EEZ samples; for high-seas samples, list the BBNJ batch identifier, or `NA` if your state is not a Party or the samples predate the Agreement.

Collections made before the Agreement entered into force for a given Party are generally outside its notification rules, but Parties have [made declarations](https://treatydatabase.overheid.nl/en/Treaty/Details/013686_w?page=2) about how far this applies. Check with your national focal point when in doubt.

## Nagoya Protocol compliance for shared tissue samples

Tissue samples and DNA extracts shipped to you by international collaborators must arrive with proof that they were legally accessed in the provider country. The collaborator who collected them is responsible for obtaining that proof, and the receiving lab checks it before accepting the samples. Sharing of sequence data is covered separately.

The [Nagoya Protocol](https://www.cbd.int/abs/text/articles/default.shtml?sec=abs-17) has applied since 12 October 2014. Under it, a provider country can require prior informed consent (PIC) and mutually agreed terms (MAT) before its genetic resources are used. When the country publishes the permit on the [ABS Clearing-House](https://absch.cbd.int/about/whatitdoes), an internationally recognized certificate of compliance (IRCC) is generated automatically, serving as evidence of legal access. Obligations follow the samples, so they apply even if the receiving lab's country is not a Party.

### Roles

| Who | Responsibility |
| --- | --- |
| Collaborator (provider-side) | Checks the provider country's ABS rules, obtains PIC/MAT or confirms none are required, and sends copies with the shipment |
| Receiving lab | Confirms the paperwork covers the intended use before accepting samples; stores documents with the sample records |
| Project data managers | Ensure ABS references appear in the metadata and that restrictions are respected when samples move again |

### Before samples are shipped

1. Look up the provider country on the ABS Clearing-House: its ABS measures, competent national authority and national focal point.
2. Confirm that the PIC/MAT terms allow export, the planned use (e.g., population genomic research), and any transfer to the receiving lab and to other project partners.
3. Put a material transfer agreement (MTA) in place between the collaborator and the receiving institution. It should state permitted uses, whether onward transfer to third parties is allowed, whether commercial use is excluded, and what happens to leftover material (return, destruction or long-term storage).
4. Obtain other permits the shipment needs, which are separate from Nagoya: CITES permits for listed species, export permits from the provider country, and import permits in the receiving country (in the US, for example, from USFWS or USDA APHIS, depending on the taxon).
5. Ship only once copies of all documents have been received and checked. Samples arriving without documents should be held, not processed.

### Special cases

- **Older collections.** Material accessed before Nagoya entered into force for the provider country is generally outside its scope, but national ABS laws may predate it. Record the original collection date so this can be shown.
- **Countries with no ABS requirements.** Record that the collaborator confirmed no permit was needed, with the date and source (e.g., the ABS Clearing-House country profile or the national focal point).
- **Museum and biobank material.** Request the institution's ABS documentation for the specimens, not just a loan agreement.
- **Samples from areas beyond national jurisdiction.** These fall under the BBNJ Agreement instead (see Sampling international waters).

### Metadata and record keeping

- Record in `permitInformation` the IRCC number(s), or the permit ID and issuing authority when no IRCC exists, plus the MTA reference and any CITES or export permit numbers. Separate them with ` ;  `.
- Keep copies of PIC, MAT, MTA and permits with the sample records for at least 20 years after the samples are last used; this matches the retention period in the EU ABS Regulation, which applies to EU partners.
- Flag any use restrictions (e.g., no onward transfer, non-commercial only) in `occurrenceRemarks` so they are visible to anyone who later receives the samples.

## Pre-submission checklist

- [ ] Every required field is filled, with `NA` where a value is unknown or does not apply
- [ ] Every materialSampleID is unique and matches the sequence file names
- [ ] Controlled-vocabulary values match the template exactly
- [ ] Coordinates are in decimal degrees, with correct signs and latitude/longitude not swapped
- [ ] Plotting the coordinates on a map puts each sample where expected (not on land for marine samples, or vice versa)
- [ ] Coordinates for CR, EN and VU species are generalized, and uncertainty and remarks are updated
- [ ] No coordinateUncertaintyInMeters value is 0
- [ ] Depths are in meters, with minimum ≤ maximum
- [ ] Every sample has a batch\_ids value, or NA if extraction or sequencing is still pending (to be updated once known)
- [ ] Permits are listed for all samples, or their absence is explained
- [ ] The file is saved as UTF-8 with the template's column order unchanged

## Open questions for the team

These came up while drafting from the template and should be settled before the guidelines are shared.

- [ ] **Depth status mismatch.** minimumDepthInMeters is Recommended but maximumDepthInMeters is Required. Should both be Required (aquatic samples) or both Recommended?
- [x] **Missing-value convention.** The template does not say what to enter when a required value is unknown. The draft proposed `unknown` and `not applicable`; decided to use `NA` for both instead.
- [x] **Generalization categories.** The template distinguishes "endangered" (10 km) and "threatened" (1 km), but in IUCN terms "threatened" covers CR, EN and VU. This draft maps CR and EN to 10 km and VU to 1 km. Decided: CR and EN → 10 km, VU → 1 km, using the stricter of the IUCN category or a national/regional listing (see Protecting sensitive locations).
- [x] **Shifting vs. rounding.** The template says to "adjust" coordinates by ±0.1 or ±0.01. Random shifts can place marine samples on land; rounding to fewer decimal places (used in this draft) avoids that and is easier to document. Decided: round, with an optional one-unit shift where needed, checking that marine points stay at sea and widening the uncertainty to cover the shift.
- [x] **WGS84 uncertainty.** The template comment says the uncertainty for WGS84 is 250 m. That figure does not match standard georeferencing guidance, where datum-related uncertainty matters mainly when the datum is unknown. Check the source and revise.
- [ ] **Location vs. locality.** In Darwin Core, `locality` is the specific place description and broader names go in `higherGeography`. The template uses `locality` for the broader names. Consider renaming to avoid confusion when data are exported.
- [x] **Field name vs. term.** The column is named `country` but follows the Darwin Core term `countryCode`; likewise the date columns are `yearCollected` etc. rather than `year`, `month`, `day`. Consider aligning names with the linked terms.
- [x] **NAVD88.** This is a vertical datum and should not appear as an option for geodeticDatum.
- [ ] **environmentalMedium link.** The term's link in the template includes a tracking parameter (`?utm_source=…`) and the batch\_ids link points to a MIxS term that should be checked. Clean up both.
- [ ] **Unfinished template text.** permitInformation and batch\_ids still read "TO DO: ADD EXAMPLES", and locationRemarks and occurrenceRemarks have no status. This draft treats the remarks fields as Optional.
- [x] **Typos in the template:** find → replace in the template spreadsheet: Seperate → Separate; Concenate → Concatenate; eb separated → be separated; jurisdication → jurisdiction; specifiy → specify; Relevent → Relevant.
- [ ] Open questions for the team: should ABS information get its own columns instead of sharing `permitInformation`? Two candidates are `absStatus` (controlled vocabulary: `IRCC`, `permit without IRCC`, `not regulated by provider`, `pre-Nagoya access`, `NA`) and `mtaReference`.
