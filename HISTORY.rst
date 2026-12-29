=======
History
=======
2026.12.29.1 -- Bugfix: the reference library's check reads ATcT partners
    * ``seamm-thermochemistry-references check`` recomputes each derived value from its
      reaction. A species of the reaction taken from ATcT was looked for in the library
      file, where it never is, so the value was reported as a problem and was not
      checked. ATcT's values now come from the installed ATcT tables.
    * A value that still cannot be checked says "not checked" and why.
    * CBH results and the libraries do not change.

2026.12.29 -- Bugfix: the anchor of a CBH reference follows its chain of derivations
    * A reference from a reaction whose other species come from reactions themselves is
      now on the scale of the source at the end of the chain. Before, only the first
      step was read, so CH3P(O)Cl2 from POCl3 (tier A) and CH3PCl2 (from a reaction
      tied to tier A) had no anchor, and PH3 or POCl3 beside it came from JANAF.
    * A value whose chain ends at different sources is still anchored on none, and so
      is one whose derivations form a circle or name a reaction value that is not in
      the libraries.
    * Nothing changes with the published libraries, which have no such chains.

2026.12.24 -- CBH references on one scale, and a source for boron compounds
    * CBH references that a reaction ties to another source's values now count as that
      source's when one source is looked for per element. Before, a set with such a
      value had no common source, so each reference took its own best value: for
      diethylphosphane PH3 came from JANAF (5.40 kJ/mol) beside CH3PH2 from SEAMM's
      tier-A values, whose PH3 is 7.48, and CBH-1 was 2.08 kJ/mol too high. PH3 is now
      the tier-A value there. Sets without an anchored value resolve as before.
    * The anchor is read from the value's derivation in the library. The SEAMM-reaction
      values published in 2026.12.23 have none and are taken as anchored on the tier-A
      values, which they are.
    * The note about several sources says when they are on one scale.
    * ``add-curated`` reads ``vuori2022.csv``, the W1X-1 gas-phase enthalpies of
      formation at 298 K of 108 boron compounds from Vuori, Rautiainen,
      Kolehmainen and Tuononen, Dalton Trans. 51, 15816 (2022), Table 1 (CC-BY
      4.0), into the source "Vuori-2022" (computed, 2 sigma about 6 kJ/mol).
    * It ranks behind W4-17 and behind SEAMM's own tier-A values, so ATcT, the
      experimental sources, W4-17 and tier-A values are used where they exist.
      Boron had almost no reference values beyond the atom, so CBH could not reach
      most organoboron compounds.

2026.12.6.2 -- Bugfix: energies are no longer stored without their geometry
    * The geometry table holds one structure per species, charge, multiplicity, level
      and conformer. When a harvested structure was a second one at such a key (a
      duplicate within tolerance, or a differing one that is only logged), its geometry
      row was not stored, but its energies were, under its own geometry hash. No
      lookup could reach them, since energies are found through their geometry row.
      Such energies are now left out too, and reported as skipped with the row the
      store kept.
    * Energy rows are written after the configuration's geometry rows, so each links to
      its geometry row. Before, an optimizer's energy harvested ahead of the
      thermochemistry results was left without the link (lookups used the hash, so
      results were not affected).

2026.12.6.1 -- Bugfix: an energy refused for its geometry no longer reaches the fragment table
    * Harvesting refuses an energy whose calculation ran on a different geometry from
      the configuration it is stored with (e.g. an earlier optimization's energy that
      stayed with the configuration after a tighter one moved the atoms). The guard
      kept it out of the energy table only: it still made a fragment row, filed under
      the final geometry and its level, and an energy that came with its own ZPE and H
      would also have made a geometry row. The guard now runs first, so a refused
      energy makes no row in any table.

2026.12.6 -- A cluster is never rigid, so harvesting one no longer hangs
    * A species of more than one molecule or ion (a cluster such as (MeCN)7.Br-, or an
      ion pair of more than two atoms) is not rigid: the arrangement of its parts has
      many minima. Before, the rigidity check embedded it and compared the embeddings
      over every way of swapping its identical parts, which ran for hours and held up
      the JobServer's harvests (job 6129). Atoms, diatomics and single molecules are
      classified as before.

2026.12.5 -- The geometry level in the fragment table's key (schema 5); flags on rows
    * A fragment record of an energy alone -- a single point at a higher level -- is
      now keyed on the level of the geometry it was computed on as well. Before, single
      points at one level on geometries of two levels (revDSD on r2SCAN-3c and on PBE0
      geometries, say) shared a key, so the second was kept out as a duplicate. A
      record with thermal data is at its own frequency level, as before.
    * FragmentStore.get() takes geometry_level= to keep only records on a geometry of
      that level; a record whose level is not known never matches it. Lookups that do
      not give it return what they returned before.
    * The ladder's fragment-table fallback takes the energy and the frequencies from
      two records only when the energy was computed on the frequency level's geometry;
      otherwise the species is reported missing, with the reason.
    * Harvesting places a single point on the frequency level of its configuration's
      thermal data, or on the geometry table's level for its geometry; an energy
      alone at the level its structure was optimized at (a run without thermal
      corrections, whose "optimization converged" record says so) is on its own
      geometry, its level its energy fingerprint.
    * Stores are migrated to schema 5 with every row and id kept, the level of each
      single point found from the store itself (the thermal record of the same job
      and configuration, or the geometry table), else left unknown (''). A writer
      opening an older store migrates it after an exact copy,
      <file>.pre-schema5-<date>; "seamm-thermochemistry-fragments migrate" takes
      --dry-run and --key-only (the schema alone, model chemistries as they are).
      Older versions read a schema 5 store but do not write it.
    * Rows can be flagged by hand, e.g. "unverified source: ..." for rows whose source
      configuration is gone: "seamm-thermochemistry-fragments flag --job JOB
      --configuration C ... --text TEXT" (or --table and --id; --clear REASON clears
      them; --dry-run), and "flagged" lists them. A flag is an entry in row_history,
      so it needs no schema change: the values and keys stay, and every lookup still
      returns the rows, with the flags in record["flags"] and a warning; the ladder
      copies them into the provenance and lists the flagged species. Superseding a
      flagged row's values clears its flags, merges carry them for the rows they
      insert, and an official build leaves flagged rows out and lists them in its
      report.

2026.12.4 -- Bugfix: the harvest takes listed species whatever their system's name
    * harvest_job() kept only systems named CBH:<SMILES> and skipped the others
      silently, so a species the Thermochemistry step computed in place -- the
      species-only path, and a CBH target -- was never harvested, though the job listed
      it in its marker: such jobs came back with nothing harvested and nothing
      skipped. With a list of species (the marker's), a system with another name is
      now harvested if its structure, by canonical SMILES, is one of them, with the
      store's usual checks (convergence, structure, hypervalent centres).
    * Every system that is not harvested is reported in "skipped" with the reason,
      never passed over silently: not in the job's list, or not a CBH species and no
      list to match it against.
    * The SMILES of an atom (no bond set) is found without writing to the job's
      database, which the harvest opens read-only.
    * A structure harvested as the job computed it -- a species-only record or a CBH
      target, not the lowest of its conformers -- never takes a species' default key
      unless the species has only one conformer (is_rigid: no rotatable bond, counting
      OH, NH and COOH rotors but not symmetric tops such as CH3 or CF3; no non-aromatic
      ring of four atoms or more; and 20 embeddings, seed 0xF00D, all within 0.1 Å of
      one minimum). Otherwise it is stored as the conformer "as given: <job>/<system
      name>" in the geometry and energy tables only, so it cannot pre-empt the lowest
      conformer's rows for later CBH calculations.
    * Such a structure is a candidate for a species' lowest conformer only if it is a
      known optimized, converged minimum without imaginary modes; when it is chosen
      over the default row it is said (the row's note, and the log).
    * An "optimization converged" record of 0 or False (ORCA stores 0 or 1) now means
      not converged; before, only "no" did, so a failed ORCA optimization that the
      Thermochemistry step did not repeat counted as converged. No row in ChemAI's
      store came from such a configuration.

2026.12.3 -- Enhancement: a fitted ZPE scale factor for PBE0-D4/def2-TZVPP
    * ZPE_FACTORS has PBE0/def2-TZVPP, 0.9815, fitted like r2SCAN-3c's 0.9899 to the
      anharmonic ZPVEs of 22 W4-2006 molecules from PBE0-D4/def2-TZVPP analytic Hessians
      (leave-one-out 0.9796-0.9829; RMSD 1.14 -> 0.57 kJ/mol). Before, def2-TZVPP had
      no factor. It carries the same caution as r2SCAN-3c's: fitted on molecules of up
      to 6 atoms. PBE0/def2-TZVP keeps Truhlar's 0.975.

2026.12.2 -- Bugfix: hypervalent species are checked, not refused; ClF2 is a doublet
    * check_structure() reported a species whose SMILES RDKit's valence rules refuse (a
      hypervalent centre: FBr(F)F, FBr(F)(F)(F)F, FCl(F)(F)(F)(F)(F)F, Cl[Cl-]Cl,
      F[Cl]F) as a problem, "not a SMILES RDKit can read", so a correct structure was
      taken for one that had changed. Such a SMILES is now read with the valence rules
      relaxed (mol_from_smiles, as the CBH reads it) and checked as before: atoms,
      the connections perceived from the coordinates, formal charge, contacts. That it
      was read so is logged and returned in the new optional notes list.
    * The multiplicity is now checked by the parity of the electrons, which needs no
      radical perception, so it is checked for hypervalent species too.
    * ground_state_multiplicity() gave F[Cl]F (ClF2, 35 electrons) a singlet: RDKit
      perceives no radical on a hypervalent centre. The unpaired electrons now take the
      parity of the electrons, so ClF2 is a doublet. Species RDKit reads as they are
      are unchanged.
    * Hypervalent species are kept out of the fragment store for now: harvest refuses
      them ("not stored: ..."), and the store check lists them.
    * Fluoro- and chloromethylidyne, CF and CCl ([C]F, [C]Cl, X 2Pi), are doublets in
      the ground-state tables; their SMILES' three dots made them quartets.
    * New electron_count(smiles): the electrons of a species, whose parity is that of
      its unpaired electrons.
    * RDKit is kept below 2026.9.3: that release's ETKDG no longer embeds one strained
      cage fragment with the CBH's fixed seed, which would change which stereo labels
      such fragments keep. Production runs 2026.9.2.

2026.11.25 -- Bugfix: references are found for any resonance form of a species
    * ATcT entries and the reference library were matched by canonical SMILES only, so
      a species written as another resonance form was not found: methyl azide's CBH
      failed because its HN3 fragment, N#[N+][NH-], did not match ATcT's hydrazoic
      acid, N=[N+]=[N-]. The same affects azides, diazo compounds, nitrile oxides and
      isocyanides.
    * When the SMILES finds nothing, an entry now matches if it has the same standard
      InChIKey and the same hydrogens on the same atoms. The standard InChIKey alone
      would also match tautomers (2-pyridone and 2-hydroxypyridine), which are other
      species with other enthalpies of formation, so the hydrogens are checked too.
    * Only an unambiguous match counts: the entries of one species (one ATcT CAS
      group, one library species). The InChIKey and the connectivity key ignore
      radicals, so a multiplicity of 3 or more matches only an entry labelled with
      that spin state (a quintet [CH][CH] CBH fragment is not acetylene).
    * ATcT entries labelled as transition structures ("TS") are never used: the
      cyclopropyl cation had been given ATcT's transition-structure value.
    * CBH species' ground-state multiplicities: CH, ethynyl and linear C3H are
      doublets; acetylene, C2, linear C3 and vinylidene singlets; linear C4 and the
      carbon atom triplets. Carbon-cluster CBH fragments write them with radical
      dots, whose count gave quartet CH (which took ATcT's excited quartet value),
      sextet ethynyl and octet C3H. The tables of ground states now match a species
      however it is written.
    * New functions ``connectivity_key``, ``inchikey`` and ``same_species`` in
      ``seamm_thermochemistry.atct``.

2026.11.23.1 -- The harvest stores the ZPE unscaled when a job stored it scaled
    * Newer Thermochemistry steps store each species' ZPE as used, scaled by its factor
      s and with H(T) built on it, and record the factor as ``ZPE scale factor``. The
      fragment store keeps ZPEs unscaled, so each preset can apply its own factor: the
      harvest now stores such a species' ZPE as ZPE / s and its H as H − ZPE + ZPE / s.
      Species from older jobs, without the factor, are stored as before.
    * When no frequency correction applies, the harvest checks that ZPE = s × ZPE
      uncorrected, and refuses a species that does not agree or whose factor is not
      positive. A level with a per-frequency correction (PM7) keeps its corrected ZPE.

2026.11.23 -- Bugfix: ATcT covariances of species listed to 0.1 kJ/mol are accepted
    * The check that an ATcT covariance block is on the 95 % scale compared the square
      root of each diagonal element with the listed uncertainty as if every one were
      listed to 0.01 kJ/mol. A few are listed to 0.1 (SiH3Br 1.4, SiH3Cl 1.3, SiH3OH
      1.2), so any block containing them was refused, and CBH reactions that needed
      it fell back to combining the reference uncertainties in quadrature, which
      overstates them. The check now follows the precision each uncertainty is listed
      to, and still refuses a matrix on another scale.

2026.11.22 -- Bugfix: rotamers of an acid group are kept apart as conformers
    * The check whether a lower geometry is a new conformer now tells RDKit explicitly
      not to treat the two O atoms of an acid group (and other conjugated terminal
      groups) as equivalent. Its results don't change today, since the store keeps the
      hydrogens, but the check no longer depends on that.

2026.11.20.1 -- Bugfix: hypervalent Si, Ge, Sn and Xe centres are kept whole in CBH
    * The isodesmic (CBH) fragments now treat Si, Ge and Sn with more than four bonds,
      and Xe with any, as hypervalent centres, like S, P, As and the halogens. They
      are kept with their heavy neighbours, so SiF6 2-, GeF5-, SnCl6 2- and XeF4 are
      trivial at every rung, and germanates such as the bis(catecholato)
      fluorogermanate give a GeO4F fragment at CBH-0. Before, they were cut into
      hydrides such as SiH6 2-, GeH5- or XeH4, which are in no reference set.
    * Ordinary four-valent Si, Ge and Sn compounds are cut as before.

2026.11.20 -- Internal: the harvest hook names the file it consumes
    * The JobServer's ``job_finished`` hook that harvests jobs run on a cluster into
      the fragment store now lists its marker, ``harvest_fragments.json``, in a
      ``consumes`` attribute. seamm-jobserver 2026.11.20 removes a finished job's
      directory on the remote host after checking that its files came back; the
      marker is renamed here once harvested, so it is left out of that check.

2026.11.19.1 -- Reference sources in the order of the atomic heats; Gurvich (TSIV)
    * The reference library's sources now rank in the order used for the atomic
      enthalpies of formation: CODATA and the OECD-NEA thermochemical database
      (NEA-TDB), then printed JANAF, values derived from these, the new source for
      Gurvich's tables (TSIV, Thermodynamic Properties of Individual Substances),
      the NBS tables of 1982, D0, the WebBook and the primary literature. The
      ranks are stored in each library file, so the installed library keeps its
      order until the next version is published.
    * A clarification of the rule that lets one source's value replace another's
      when it agrees and is far more precise (its uncertainty below a third): with
      one source per element, it now applies whichever of the two sources ranks
      higher. Before, a better-ranked source could not replace the value of the
      source chosen for an element. With the new ranks this keeps every result as
      it was: checked over the published library's phosphorus species and every
      pair of species that share an element ATcT lacks.

2026.11.19 -- Bugfix: rotamers of hydrogens were never considered for the lowest conformer
    * The lowest force-field conformer of a species, the start of each CBH species,
      came from RDKit embeddings pruned by the RMSD of their heavy atoms, which
      merged rotamers that differ only in where hydrogens point. Diarsine and
      ethanol had one conformer each, so diarsine was always built gauche,
      although trans is its ground state (1.4 kJ/mol lower at CCSD(T)).
    * The embeddings are now minimized without pruning, and minima with the same
      energy and interatomic distances are merged, so mirror images count once
      but hydrogen rotamers do not.
    * The new ``cbh.conformer_candidates`` gives the distinct low conformers,
      lowest first with their force-field energies, so that a caller can rank the
      lowest few at a better level: the force fields do not always rank them
      right (UFF puts gauche diarsine 0.2 kJ/mol below trans).
      ``cbh.lowest_conformer`` still gives the lowest by the force field.

2026.11.18.2 -- Bugfix: the installer ignored Zenodo errors
    * When Zenodo answered with an error, which it did often on 2026-11-18, the
      installer printed "Could not install ..." for the fragment store, reference
      library or computed values but still finished successfully, so installations
      silently kept old data; an error for the thermochemistry database itself
      stopped the update before the other files were tried. Brief errors (server
      errors, rate limiting, empty replies, dropped connections) are now tried
      again, up to four times over about a minute; every file is still attempted
      if one fails; and anything that still failed is named at the end and the
      installer exits with an error, which seamm-manager reports.

2026.11.18.1 -- Bugfix: ATcT values for the wrong E/Z isomer
    * ATcT records some cis/trans (E/Z) isomers under one SMILES without stereo,
      naming the isomer only in its descriptor (e.g. ethanimine, difluorodiazene,
      formamide enol), next to a generic entry. A lookup with a defined E/Z then
      returned the generic entry for every isomer, e.g. 41.16 instead of 39.58
      kJ/mol for (E)-ethanimine, and 73.4 instead of 78.9 for (E)-FNNF. It now
      returns the entry labelled as that isomer ("trans" or "E", "cis" or "Z";
      formamide enol's anti/syn), taking its lowest conformer as the
      reference convention has it for conformers sharing one SMILES, and
      otherwise none, since the generic entry is another isomer's value or a
      mixture's.
    * The same rule holds for every source of reference values: ATcT, the
      reference library and the computed values give a query with a defined E/Z
      that isomer's value or none. Conformer labels and queries without E/Z are
      unchanged.

2026.11.18 -- The OECD-NEA thermochemical database as a source of reference values
    * The reference library can take values from the OECD-NEA thermochemical
      database (NEA-TDB), starting with its selenium volume (Olin et al., 2005). It
      ranks just behind CODATA, whose key values it adopts, and ahead of the NBS
      tables of 1982, so where both give a species the NEA value is used.

2026.11.16.1 -- Bugfix: converting reference values with Ga, As or Se between 0 K and 298 K
    * Converting a reference value between 0 K and 298.15 K needs the enthalpy
      H298 - H0 of each element's standard state. Ga, As and Se, which CODATA
      lacks, were missing, so a value given at one temperature only for a species
      containing them could not be used at the other. They now come from
      NIST-JANAF (Ga) and the NBS tables of 1982 (As, Se).
    * For maintainers: the reference library's Zenodo description now describes
      held values correctly (held, so not used; a computed value is used instead
      where one exists).

2026.11.16 -- The installer installs the computed reference values
    * The computed reference values, enthalpies of formation computed with SEAMM's
      tier-A recipes, are published on Zenodo as a record of their own (concept DOI
      10.5281/zenodo.24265267), apart from the experimental reference library. The
      installer now installs them as ``references-computed.db`` beside the library,
      where the Thermochemistry step reads them, and ``update`` brings them to the
      newest published version, keeping a copy that was edited by hand.
    * Version 2026.11.16 has eight species: ethane-1,1-diol, 2,2-difluoropropane,
      2-fluoro-2-methylpropane, 1-chloro-1,1-difluoroethane, methylcyclobutane,
      1H-imidazole, isoxazole and naphthacene.
    * For maintainers: ``scripts/publish_computed_to_zenodo.py`` publishes new
      versions.

2026.11.15.3 -- Internal: Zenodo script credits the primary-literature source and describes W4-17 as computed
    * ``scripts/publish_references_to_zenodo.py`` credits the new "Literature"
      source and says that W4-17's values are computed. It made reference library
      v2 (Zenodo record 24264179). The installed package is unchanged from
      2026.11.15.2.

2026.11.15.2 -- Computed reference values in their own layer; W4-17 counts as computed
    * Enthalpies of formation computed with SEAMM's high-level (tier-A) recipes now
      have their own file, ``references-computed.db``, beside the published
      library, kept apart from the experimental values.
      ``seamm-thermochemistry-references add-computed VALUES.csv`` fills it. Each
      value records its recipe, the SEAMM job, the geometry and conformer, and how
      its H298 - H0 was obtained. Values that look like local paths are refused.
    * A computed value is used only with "Supplementary references" set to
      "compilations and computed" (the default), and always after every
      experimental value: a species with an experimental value never takes a
      computed one, whatever the sources' ranks. Results that use one are labelled
      "computed references".
    * W4-17's values are computed, and are now handled as such: "compilations" is
      strictly experimental and no longer uses them. Under the default they are
      still used, labelled "computed references" instead of "mixed". Computed
      sources rank behind every experimental one (W4-17 80, tier-A 90); a computed
      value is used instead of an experiment for a species only when the
      experimental value is held, with the reason and who decided.
    * For building the library: the WebBook importer now follows an InChI that
      matches several WebBook entries to the one with data, and reads the
      individual measurements behind a WebBook average. Measurements from the
      primary literature have their own source. A recorded decision can name the
      year of the measurement it accepts, when two give the same value, and
      ``sources --rank NAME=RANK`` changes a source's rank, recorded in its notes.

2026.11.15.1 -- Bugfix: "lookup" and "geometries" found nothing without a fingerprint
    * ``seamm-thermochemistry-fragments lookup`` and ``geometries`` answered "No
      record." or "No geometry." for species that were in the store, even ethane,
      unless given the fingerprint: ``--model-chemistry`` matched only unverified
      rows, and with no level nothing matched. Without ``--fingerprint`` they now
      browse the store: the rows at ``--model-chemistry``, verified ones too (listed
      first), or, with no level, the levels the species is stored at. With
      ``--fingerprint`` they answer as a calculation would, as before.
    * When nothing matches they say why: the species is stored at another charge or
      multiplicity (radicals need ``--multiplicity 2``), at other levels, which are
      listed, or only in quarantined rows.
    * ``list``, ``lookup`` and ``geometries`` print the fingerprints, so they can be
      copied into ``--fingerprint``. How the Thermochemistry step finds stored values
      is unchanged.

2026.11.15 -- Bugfix: unconverged species could reach the fragment store
    * A species whose optimization had not converged was kept out of the store by
      a running job, but a job on a cluster, which cannot write the store itself,
      was harvested when it returned to its JobServer with all its species,
      including those. The harvest now refuses a species whose recorded
      "optimization converged" is "no", and the JobServer hook harvests only the
      species the job listed as storable.
    * Results from before convergence was recorded are taken and counted ("no
      convergence record"); "harvest --require-converged" refuses them instead.

2026.11.13.4 -- Bugfix: CBH species that the force fields build wrongly
    * The CBH species started from the lowest of several force-field (MMFF94 or
      UFF) conformers even when the force field had broken the structure: bridged
      Al2Cl2 fragments came out with both chlorines on one spot, and the
      calculation then crashed (PPE1694). Species with a metal centre or an atom
      with more than four electron domains (SF4, SF6, ClF3, PF6-) are no longer
      built by the force fields (lowest_conformer raises ConformerError, so the
      caller keeps molsystem's structure from the SMILES), and conformers with
      atoms too close together or bonds pulled apart are skipped. The new
      geometry_problem() makes the same check on any structure.

2026.11.13.3 -- Bugfix: CBH fragments that could not be built
    * A small fused or bridged ring cut out of a polycyclic target kept the
      target's stereo labels, which for tiny rings describe a trans fusion no
      structure has (e.g. C1[C@H]2C[C@@H]12, bicyclo[1.1.0]butane, which can only be
      cis), so the fragment could not be built and the CBH rung failed (four
      fragments of PPE1694). When such a fragment cannot be built in 3D with its
      labels, the labels on its small-ring fusion atoms are now dropped. Labels that
      describe a real choice, such as cis- and trans-bicyclo[4.2.0]octane, are kept.

2026.11.13.2 -- Bugfix: nothing replaces a quarantined row automatically
    * A harvest refused nothing with imaginary modes, unlike a write-back: a trial
      harvest of a job that had [CH3-] as its D3h saddle (687i) put it back and
      replaced the row quarantined for exactly that. Every harvest now refuses a
      geometry with an imaginary mode beyond 20i cm^-1, with every energy on it.
      Earlier harvests stored such rows (not offered for reuse); those stay, but
      harvesting the same jobs again no longer adds them.
    * A harvest, write-back or merge that brings a row whose key is held by a row
      quarantined by hand (``UNUSABLE: <reason>``) keeps the quarantined row, logs
      the attempt in the history (kind ``quarantined``) and reports it: a
      "quarantined" tally and a line in the harvest's skipped list. Before, any
      valid row replaced it silently.
    * Releasing a quarantine is a person's decision. The values kept out are
      listed as release candidates (``seamm-thermochemistry-fragments
      release-candidates``: species, quarantined and new values, job), and
      ``release ID ... --reason TEXT`` releases them in one command; ``harvest
      --supersede <reason>`` and the store's ``supersede`` methods also release.
      The reason records the quarantine released. The new values must pass
      every check of the harvest first, and a quarantined row can never
      supersede another.

2026.11.13.1 -- Bugfix: lookups prefer records with thermal data
    * When a level has both a record with the energy alone (stored by a run
      without thermal corrections, e.g. MOPAC's enthalpy of formation taken as the
      enthalpy) and one with the ZPE and enthalpy, the fragment store's lookups
      return the one with thermal data, so a run with harmonic thermal
      corrections is not left without them.

2026.11.13 -- Per-frequency corrections, starting with PM7
    * New: ``frequency_correction``, a table of corrections applied to each
      harmonic frequency, keyed by model chemistry like the ZPE scale factors. The
      first is PM7's (Rozanska et al., J. Chem. Eng. Data 59, 3136 (2014), eq 1),
      with its citation, the elements of its fit (C, H, N, O), the raw frequencies
      where the map is discontinuous (98-125 and 2400-2600 cm^-1) and the largest
      raw frequency it covers (2900 cm^-1; higher ones are left uncorrected).
    * The harvest adds a correction's tag to the frequency fingerprint of thermal
      data computed with it, also when the program gave no fingerprint, so
      corrected and uncorrected ZPEs and enthalpies never share a key.

2026.11.12.2 -- The official reference library from Zenodo
    * The installer installs and updates the official reference library,
      ``references-official.db`` (Zenodo concept DOI 10.5281/zenodo.24175073),
      beside the ATcT cache, as it does the official fragment store: a newer
      published version replaces it whole, keeping a backup; an edited copy is kept
      unless ``update --force``. ``check`` reports it.
    * ``scripts/publish_references_to_zenodo.py`` (maintainers) publishes a library
      built with ``seamm-thermochemistry-references``, stamping its DOI and version
      into the file and writing a build report.

2026.11.12.1 -- The supplementary reference library
    * A library of enthalpies of formation that ATcT lacks, ``references.db`` (local)
      and ``references-official.db`` (published), beside the ATcT cache. It keeps
      every value each source gives with its original citation, the value chosen and
      why, and how derived values were derived. Uncertainties are kept as stated,
      with their level.
    * Built-in rules: Burcat is never a source; no P species from the online JANAF
      tables; estimates are used only when someone accepts them, which is recorded;
      a later source replaces an earlier one only when it is three times as precise
      and agrees; derived values are rechecked against their partners; ions are
      stored in ATcT's stationary-electron convention.
    * Sources, in rank order: printed JANAF, derived values, CODATA, the NBS tables
      of 1982, spectroscopic D0, W4-17 and NIST WebBook measurements. Each value
      cites its original source and credits the compilation.
    * ``ReferenceResolver`` takes each CBH reference species from ATcT, else the
      user's own references, else the library by rank, else computed references,
      with one source per element where possible. Library uncertainties include
      each source's rms offset from ATcT and are combined in quadrature.
    * ``seamm-thermochemistry-references`` lists and shows values, checks
      derivations and records accepts and holds. For maintainers building the
      published library, it also reads curated CSVs, reads NIST WebBook pages, and
      measures each source against ATcT.
    * The library file itself is published separately; the Thermochemistry step
      uses it from thermochemistry-step 2026.11.12.2.

2026.11.12 -- The parts of energies in the fragment store
    * An energy row keeps the parts of its energy (HF, correlation, triples, ...)
      when the calculation reported them, from the job's ``energy parts`` property,
      for composite recipes that treat the parts separately.
    * A row stored without parts gets them when the same calculation is harvested
      again with them: the same key and an energy within 1e-10 E_h. Otherwise the
      row is left as it is and the attempt is logged.

2026.11.11.13 -- Bugfix: ATcT lookups of hypervalent halogens no longer raise
    * Bug fix: ``canonical_smiles(..., stereo=False)`` raised RDKit's
      ``AtomValenceException`` for molecules read without the valence check (ClF3,
      BrF5, BrO2, Br3, ClO2, charged S such as O=[S-](=O)=O) when ``RemoveHs``
      re-sanitized them, since 2026.11.11.4. Every ATcT lookup of such a species
      failed, and building the index of a newly downloaded ATcT version (1.228) failed
      outright. ``RemoveHs`` now keeps the molecule unsanitized in that case; every
      SMILES that already worked gives the same result.

2026.11.11.12 -- A fragment store from newer code is never written
    * A fragment store whose schema version (``PRAGMA user_version``) is higher than
      this code knows is never written, whatever ``fragment-store-writable`` says:
      opening it for writing raises ``NewerSchemaError``, ``store_is_writable()``
      returns why, and the JobServer hook leaves the job's marker for a JobServer
      with newer code. It is still read, as the older schema, with one warning.
    * This guards the coming schema 5 (a quarantine column): once this release is on
      every installation, older code can no longer write a store it does not fully
      understand.

2026.11.11.11 -- The installer sets up the official fragment store and ATcT
    * ``seamm-thermochemistry-installer install`` and ``update`` (which ``seamm-manager``
      runs) now also install the official fragment store
      (``fragments-official.db``, from its Zenodo record, concept
      10.5281/zenodo.24139305), verified against Zenodo's checksum and replaced whole
      by newer published versions with a backup; and the Active Thermochemical Tables
      from atct.anl.gov when no version is cached. ``check`` reports both and offers
      to install what is missing. A newer ATcT version is still added only on purpose
      (``seamm-thermochemistry-atct download``), since it changes the reference
      values of new calculations.
    * Two jobs downloading the same ATcT version at once no longer collide, and an
      already cached version is not an error where that is asked for
      (``download_all(..., exist_ok=True)``).
    * Covariance blocks fetched by parallel jobs are merged when they are saved,
      instead of the last one to save overwriting the others' blocks.

2026.11.11.10 -- Official stores keep only job ids
    * ``official build`` now reduces each job's provenance to its id (``5689`` instead
      of ``5689:/path/to/Job_005689``; a job recorded by its directory alone keeps the
      directory's name), in every row and in the history, since an official store is
      published: local directory layouts and user names do not travel with it. The
      full paths stay in the stores the rows came from. ``--keep-job-paths`` keeps
      them; the report says which was done.

2026.11.11.9 -- Write-back: quarantined rows give way; a log of every write
    * A valid new row now replaces a row quarantined by hand (model chemistry
      ``UNUSABLE: <reason>``) that holds its key, in the fragment, geometry and energy
      tables, with the old values kept as superseded ("replaced a quarantined row:
      <reason>"). Before, the quarantined row kept the key, so a species recomputed
      correctly (e.g. [CH3-], cyclic C3) could never get a usable record.
    * Quarantined rows are no longer counted as conformers when write-back decides
      whether a new geometry is a lower conformer.
    * The store keeps a log of what every harvest and every job's write-back did
      with each row -- added, a duplicate, logged, superseded or refused, and why --
      in the new ``writeback_log`` table (schema 4), shown by
      ``seamm-thermochemistry-fragments writeback-log [--job J] [--species S]``.
    * ``superseded SPECIES`` also lists the superseded geometry and energy rows of the
      species, with their old and new values, the reason and the date.

2026.11.11.8 -- Official stores: triplet ground states checked too
    * ``official build``'s spin check also refuses a singlet row of a species whose
      ground state is a triplet that a SMILES writes closed-shell
      (``cbh.TRIPLET_GROUND_STATES``: O2, S2, SO, OCCO, cyclic C3), as it already did
      for the singlets of ``cbh.SINGLET_GROUND_STATES``.

2026.11.11.7 -- CBH: aryl neighbours of hypervalent centres; more ground states
    * A hypervalent centre's neighbour in a protected ring stays with its ring and
      is capped like a methyl in the centre's fragments, so aryl sulfones,
      sulfoxides, sulfonamides, sulfonates and phosphonates keep CBH reactions
      (methyl phenyl sulfone: methane + PhSO2Me -> benzene + dimethyl sulfone)
      rather than becoming one trivial group with their ring.
    * Halogen cations bonded to two or more heavy atoms (the [Cl+3] of FClO3 written
      with charge separation) are hypervalent centres too.
    * The ground-state table gains the singlets HCF, HCCl, GeH2, AlH, BF and BCl,
      and the triplets that a SMILES writes closed-shell: O2, S2, SO, OCCO and
      cyclic C3.

2026.11.11.6 -- Quarantined rows left alone and left out
    * Rows quarantined by hand in a fragment store -- unverified, with the model
      chemistry ``UNUSABLE: <reason>`` -- are never found by a lookup. Now ``migrate``
      also leaves their text alone (it no longer reads "UNUSABLE" as a program),
      ``export`` skips them, and ``official build`` drops them and lists them with
      their reasons in its report.

2026.11.11.5 -- Checks for official stores; the structure guard's false refusals
    * ``official build`` checks every species state before writing anything: no
      saddle points, the structure guard, and the ground-state spin where it is known
      (the singlet silylenes, dihalocarbenes and BH of ``cbh.SINGLET_GROUND_STATES``,
      and ATcT's labelled spin states). A failing state stops the build unless excluded
      with a reason (``--exclude``). ``--frequency-fingerprint`` and
      ``--energy-fingerprint`` keep only the rows reachable at those levels. A report
      (``<file>.report.json``) records the sources, levels, rows, exclusions,
      SHA-256 and the seamm-thermochemistry that built it. An exclusion can name one
      conformer (a ``conformer`` column), keeping the species' good conformers.
    * The structure guard accepts a structure whose bonds are its species' at
      RDKit's default perception or at a covalent-radius factor from 1.15 to 1.5:
      the diagonals of strained four-membered rings and cages (azete, oxetene,
      N2O3) no longer read as bonds, nor do long real bonds go missing. Structures
      that rearranged or dissociated still fail at every factor.
    * Bugfix: the structure guard of 2026.11.11.1 refused two or more fluorines on
      one atom (CF2, CF3 and NF3 groups, so every fluorinated carbonate): it held them
      to the 2.2 Å meant for fluorines on different atoms, but such fluorines are
      2.12-2.17 Å apart. They now need only 2.0 Å.
    * Bugfix: the structure guard refused the singlet ground states of species
      whose SMILES has two radical electrons on one atom (BH, SiCl2, CF2, ...): it
      now checks only that the spin's parity fits.

2026.11.11.4 -- CBH: hypervalent and charge-separated groups kept whole
    * A hypervalent centre (S, Se, Te, P, As, Cl, Br, I with more bonds than its
      normal valence: sulfonyl, sulfite, phosphoryl, SF5-R, ClF3, ...) is kept
      together with all its heavy neighbours, so CBH-0 gives real molecules
      (sulfuric and phosphoric acid, methyl hydrogen sulfate) rather than
      hydrides such as H2SO2, H3PO, SH4 or SH6. A molecule that is one such group
      (SF6, dimethyl sulfone) is trivial at every rung.
    * Two bonded atoms with opposite formal charges are kept together: CO written
      [C-]#[O+] no longer gives [CH3-] + [OH3+], and aromatic N-oxides are now
      protected too.
    * Hypervalent halogens (ClF3, BrF5), which RDKit's valence check rejects,
      are read and canonicalized; other over-valent atoms (O=[N]=O) still are not.
    * ``cbh.ground_state_multiplicity`` gives a species' spin multiplicity, with the
      singlet silylenes, dihalocarbenes and BH that a SMILES writes as triplets.
    * Over the 1,694 PPE1694 molecules only the 32 with such groups change their
      reactions; the others are unchanged.

2026.11.11.2 -- The official and local fragment stores
    * The fragment store has two layers: the local ``fragments.db``, which this
      installation writes, and the official ``fragments-official.db``, published by
      SEAMM and only ever read (without locking, so it may be on a network
      filesystem). ``LayeredStore`` reads them as one, the local store first; an
      official correction (a superseded value) beats the same old value in the
      local store; differences over 0.1 kJ/mol are noted; the lowest conformer of
      either is used; and an energy may come from the other store when it is on the
      same geometry. Every row says which store it came from.
    * New commands: ``migrate`` (brings an older store up to date after a dated
      backup: the meta table, model chemistries stored bare with their program),
      ``merge`` (adds the rows of other copies), ``export`` (the local rows the
      official store lacks, as a contribution), ``official build`` (a new official
      version from the previous one and contributions) and ``duplicates
      --layers``. ``lookup`` and ``geometries`` read both stores.
    * Stores have a ``meta`` table (schema 3) recording their layer and, for an
      official store, its version. Older stores are read as local ones.

2026.11.11.1 -- Write-back from jobs; harvest of returning jobs; a structure guard
    * ``harvest_configuration`` puts one computed structure into the fragment store:
      what the harvest does for each system of a job, and what the Thermochemistry
      step now does for each species it computes. With ``write_back`` a geometry
      with an imaginary mode is refused, and a lower, structurally distinct
      conformer (RMSD > 0.05 Å) is added as ``auto:<hash>`` instead of only logged.
    * The harvest refuses a structure whose bonds, perceived again from its
      coordinates, are not those of its species, or whose charge or multiplicity
      does not fit, or that has atoms too close together (e.g. the fluorines of a
      PF6- on top of each other). ``harvest --no-structure-check`` turns it off.
    * ``store_is_writable()``: a job writes the store only on a local filesystem
      (SQLite is not safe on NFS or GPFS); ``fragment-store-writable`` in seamm.ini's
      ``[thermochemistry]`` section overrides it.
    * A JobServer ``job_finished`` hook harvests a job that the step could not write
      back (it leaves ``harvest_fragments.json``) when the job comes back to the
      JobServer's host. Needs seamm-jobserver 2026.11.11.

2026.11.11 -- Model chemistries stored with their program; lookups by several fingerprints
    * The fragment store keeps a model chemistry as the bare model and the program
      (``CMP@R2SCAN-3C`` and ``ORCA``), however it was given. The ORCA sub-steps
      name a level ``CMP@R2SCAN-3C`` and the Model Chemistry step
      ``ORCA:CMP@R2SCAN-3C``, so the two did not match by name before. Lookups
      accept either spelling and also find rows written before this change. The
      harvest now fills in the program of the fragment rows too.
    * The readers (``get``, ``geometries``, ``energy``, ``species_at``) accept
      several fingerprints, so that a caller can look each species up with the
      fingerprints expected for it: ORCA uses exact exchange (NoCOSX) for atoms and
      for Na, Mg, Zn, B and P, which changes their fingerprint at the same level.
    * The command line shows a level as ``PROGRAM:model``, as before.
    * The design of the next phases of the fragment store (write-back from jobs,
      official and local stores, automatic ATcT download) is in the developer
      guide.

2026.11.8.3 -- ZPE scale factors with their sources
    * ``seamm_thermochemistry.zpe_scale_factor(model_chemistry)`` gives the ZPE scale
      factor for a geometry/frequency level, with its source and any caution about
      its use: r2SCAN-3c 0.9899 (fitted to 22 W4-2006 anharmonic ZPVEs, molecules of
      up to 6 atoms), PBE0/def2-TZVP 0.975 (Truhlar's PBE0/MG3S value, basis-
      mismatched) and B2PLYP-D3/cc-pVTZ 0.9863 (CBH-ANL).

2026.11.8.2 -- Thermal corrections from the species map; job ids read again
    * The species map of ``harvest --species-map`` can give each structure's thermal
      corrections (E, ZPE, H at 298.15 K and the symmetry number), for jobs that
      stored only energies, so that their structures get geometry rows. They are used
      only when the map's energy agrees with the job's.
    * Bugfix: harvest read no job id from job_data.json files that start with SEAMM's
      "!MolSSI job_data" header line, so a species map naming the job matched
      nothing and the provenance lacked the job id.

2026.11.8.1 -- Harvesting jobs through a species map
    * ``seamm-thermochemistry-fragments harvest --species-map map.csv`` finds the
      systems of a job by name in a CSV map (job, system name, species; optionally the
      configuration, charge, multiplicity and conformer label) instead of by the
      ``CBH:`` prefix, for jobs whose systems are named otherwise, e.g. by ATcT id. The
      map gives the species with the stereo of its structure.
    * ``--tables geometry`` fills only the geometry and energy tables, so that several
      conformers of a species can be stored.

2026.11.8 -- Geometries and energies at different levels in the fragment store
    * The fragment store has two new tables: ``geometry``, one row per conformer of a
      species at a geometry/frequency level (coordinates, energy, unscaled ZPE and
      H(298.15 K), and the frequencies, symmetry number and moments of inertia when
      the job stored them), and ``energy``, one row per single point on a geometry,
      keyed by the geometry's hash and the calculation's fingerprint. An energy at a
      costly level is combined with the ZPE and thermal correction of a cheaper
      level's geometry when used, never stored combined.
    * ``harvest`` fills them from the same properties as before, refusing an energy
      computed on a different geometry and a geometry optimized at another level, and
      the ladder reads them first. Geometries with imaginary modes are kept but not
      reused.
    * ``seamm-thermochemistry-fragments geometries SMILES`` lists a species'
      geometries and the energies on each. Existing stores gain the tables the next
      time they are written; readers of an older store see none.

2026.11.4 -- Bugfix: ATcT lookup missed ortho/para positional isomers
    * ATcT labels positional isomers "ortho" and "para" as well as nuclear-spin isomers.
      The lookup dropped every such entry as a nuclear-spin isomer, so o- and
      p-tolualdehyde, o-benzyne, the o- and p-chlorophenyl series and similar species
      could not be found, and the error listed no candidates. Only species with at most
      three heavy atoms (H2, H2O, H2O2, CH2O, ketene ...) are now treated as nuclear-spin
      isomers; when a molecule has only such entries, the error says so and lists them.

2026.10.31 -- Superseding values within the duplicate tolerance
    * ``FragmentStore.supersede(record, reason, force=True)`` and
      ``seamm-thermochemistry-fragments harvest ... --supersede "REASON" --force``
      also replace values that differ by less than the 0.1 kJ/mol duplicate tolerance,
      so that a correction applied to a whole level of theory, such as a dispersion
      correction, reaches every record. The old values and the reason are kept in the
      superseded table as before; identical values are left alone, and ``--force``
      needs ``--supersede``.

2026.10.29.1 -- Superseding a stored fragment value
    * ``seamm-thermochemistry-fragments harvest --supersede "REASON"`` replaces stored
      values that differ (a fragment first harvested in the wrong conformer, say)
      instead of only logging them. The old values move to a new ``superseded`` table
      with the date and the reason, and the record keeps its key, so lookups find the
      new values. ``seamm-thermochemistry-fragments superseded [SMILES]`` lists them,
      and ``FragmentStore.supersede(record, reason)`` does it from Python.
    * Stores made by earlier versions gain the table when next opened for writing and
      read as having nothing superseded until then.
    * The documentation now says that the store keeps ZPEs unscaled; a ZPE scale
      factor is applied where the values are used.

2026.10.29 -- Bugfix: ring-closure atoms in CBH fragments
    * A cut atom bonded to two kept atoms (a ring closure, so rings opened with
      ``protect="none"`` or small-ring/aromatic protection off) capped only the first of
      them; the second lost a hydrogen. RDKit refilled it silently for an ordinary atom,
      but a stereocentre (a system's SMILES carries stereo tags) became a radical and the
      reaction failed to balance (propylene carbonate, FEC, bicyclo[1.1.0]butane). Both
      kept atoms are now capped, and a former stereocentre that ends up with two or more
      hydrogens loses its stereo tag.

2026.10.28.4 -- Lowest conformer for CBH species; harvest of every system
    * ``cbh.lowest_conformer(smiles, n)``: the lowest MMFF94 conformer of n RDKit
      embeddings, the starting structure for a species whose lowest rotamer is wanted
      (all-anti n-alkanes, anti ethanol), as CBH-ANL starts every species from its
      lowest rotamer; a single embedding of pentane to octane is gauche.
    * ``seamm-thermochemistry-fragments harvest --all-systems``: every system, its name
      (less the ``CBH:`` prefix) being the species, canonicalized; for jobs whose
      systems Read Structure named by SMILES.

2026.10.28.3 -- The fragment-energy store and CBH-ANL laddered reference values
    * ``seamm-thermochemistry-fragments harvest|list|lookup|duplicates``: a store of
      the energies of CBH species computed earlier, one SQLite file next to the ATcT
      cache, so that a species is computed once per level of theory. A record is keyed
      by the species (canonical SMILES, charge, multiplicity) and the opaque settings
      fingerprints of the energy and frequency calculations, with E, ZPE and
      H(298.15 K) as separate fields; a record without a fingerprint is keyed on the
      model chemistry and code version and flagged unverified. ``harvest`` is the single
      writer, run on the host: insert-or-ignore with provenance, and an attempt whose
      values differ by more than 0.1 kJ/mol is logged, never overwritten.
    * ``seamm-thermochemistry-ladder build|show|list``: laddered reference values as in
      CBH-ANL (Elliott et al. 2023): ATcT only for the CBH-0 species, every other
      species from its own CBH reaction one rung below its size at a high level, with
      the coefficients on the ATcT anchors (so a reaction's ATcT uncertainty is cᵀΣc
      exactly), the provenance, and the difference from ATcT for every ladder species
      ATcT has, whose RMS is the measured method term. Saved as a named reference set.
    * ``seamm-thermochemistry-atct covariance [--from FILE]`` caches a covariance block
      saved from a browser or fetched from the API. ATcT lists its uncertainties
      rounded up to 0.01 kJ/mol; the check of a block allows for that.
    * Bugfix: an entry lookup with an explicit multiplicity tripped over the
      nuclear-spin isomers of the matching state ("para singlet" formaldehyde).
    * The alkane drift golden case now checks the covariance uncertainties: the CBH-2
      drift of C4-C7 referenced to ATcT ethane and propane is outside the 95 % limits.

2026.10.28.2 -- The Active Thermochemical Tables (ATcT) and CBH reactions
    * ``seamm_thermochemistry.atct`` keeps a complete, unmodified copy of one version of
      ATcT (the ``/api/v1/all/`` download) under
      ``Parameters/thermochemistry/ATcT/<version>/``, with its download date and
      SHA-256, builds an RDKit index from canonical SMILES to the entries, and selects
      the entry for a molecule: gas phase and matching charge; double-bond stereo kept,
      a single stereocentre ignored; the plain ``*0`` entry over conformers unless a
      label is asked for; a labelled spin state when the multiplicity matches;
      nuclear-spin isomers never. An ambiguous match stops with the candidates listed,
      and an explicit ATcT ID overrides the rules.
    * Covariance blocks from ``/covariance/species/`` are cached per version, checked
      against the listed 95 % uncertainties, and used by ``reaction_uncertainty`` for
      the 95 % uncertainty of a reaction enthalpy; without a block the uncertainties
      are combined in quadrature and the caller is told.
    * ``seamm-thermochemistry-atct download|list|lookup|index|covariance``;
      ``download --from`` and ``covariance --from`` import copies saved from a
      browser. ATcT lists its uncertainties rounded up to 0.01 kJ/mol, and the check
      of a covariance block allows for that. ATcT data are never distributed with
      SEAMM.
    * ``seamm_thermochemistry.cbh`` generates the connectivity-based hierarchy (CBH)
      reactions of a molecule, CBH-0 to CBH-4, from its SMILES: induced fragments
      capped with hydrogens to the parent valence, keeping bond orders, charges,
      unpaired electrons, double-bond stereo (ring double bonds are cis) and the
      relative configuration of stereocentres; identical fragments merged and both
      sides cancelled; a strict balance of elements, charge, spin and heavy-atom bond
      types; trivial rungs detected. Aromatic ring systems, 3- and 4-membered rings and
      charge-separated or hypervalent groups (nitro, sulfonyl, phosphoryl, PF6-, ...)
      are contracted into single nodes by default ("ring-preserved" CBH); a rung that
      the formula cannot build (small unprotected rings) is reported as unavailable.
      Golden tests reproduce every reaction published by Ramabhadran & Raghavachari
      (2011) and Raghavachari et al. (2023) that we checked: cyclohexanone,
      cyclopentadiene, 2-oxazoline, heptanethiol, propyl pent-4-enoate, methionine
      CBH-0 to CBH-4, methyl 3-butenoate, methyl butanoate and its radical, and
      4-chlorotoluene both ring-preserved and Kekulé. ``unique_fragments`` gives the
      union of the reference species of several reactions, so that a batch computes
      each fragment once.
    * ``scripts/cbh_drift.py`` compares CBH-n enthalpies of formation with ATcT's own
      values for a set of targets, given their 0 K enthalpies at one level of theory.
      A golden case (run only where ATcT ver. 1.220 is cached) freezes the drift of
      the n-alkanes C4-C7 at CBH-2 with ATcT references for ethane and propane,
      +0.38, +1.18, +1.61 and +1.72 kJ/mol against ATcT's own values, from the
      CBH-ANL energies of Elliott et al. (2023). With the ATcT covariance block the
      95 % uncertainty of the drift is 0.18, 0.37, 0.47 and 0.63 kJ/mol (the alkane
      values are positively correlated), so the drift is significant for all four.
    * Found on the real ver. 1.220 data: H2, HD and D2 share the SMILES ``[H][H]``
      (resolved by mass), and the 20 exact element entries have no unit (kJ/mol).
    * RDKit is an optional dependency: ``pip install seamm-thermochemistry[cbh]``.
    * CI now installs the package with uv from its declared dependencies; the conda
      test environment file is gone.

2026.10.28.1 -- Bugfix: enthalpy and Gibbs energy of formation at T
    * ``formation_enthalpy`` and ``formation_gibbs_energy`` subtracted (5/2)RT per
      atom, the gas atom's own thermal enthalpy, where the Hess cycle needs the
      standard-state element's H(T)-H(0 K). The gas atom's thermal enthalpy
      cancels exactly between the two halves of the cycle. The result was too
      negative by 1.96 kJ/mol per H, 5.15 per C and 1.86 per O at 298 K: 5.8 kJ/mol
      for water, and about 5 kJ/mol per carbon atom for organic molecules. Every
      ``DfHT`` and ``DfGT`` reported by orca_step so far has this error; ``DfE0`` and
      the atomization energies were never affected.
    * The correction now uses the tabulated standard-state H(298.15 K)-H(0 K) per
      atom (halved for the diatomic gases, as ``derive_dfH0_0K`` already did). It is
      exact at 298.15 K and scaled linearly in T elsewhere, which is good to about
      1 kJ/mol per atom for gaseous standard states up to 1000 K but poor for
      solids such as graphite far from 298 K. The report states the values used.
    * The tests that encoded the wrong physics were replaced, including a check
      against JANAF data that ΔfH(298 K)-ΔfH(0 K) of water is -2.90 kJ/mol.

2026.10.28 -- Bugfix: ORCA atom runs use node-local scratch
    * ``scripts/orca_atom_multistart.py`` now runs ORCA in a scratch directory under
      ``$TMPDIR`` (node-local on a cluster) and keeps only ``orca.out`` and
      ``orca.gbw`` in the run directories. With hundreds of runs at once, ORCA's
      temporary files on the shared filesystem made the runs I/O-bound, about 18
      times slower, so many hit the 4 h limit per run.
    * A rerun of an unfinished run no longer starts from the orbitals the earlier
      attempt left behind (ORCA's AutoStart picked up the stale ``orca.gbw``): each
      run starts from its own guess, as its start name says.
    * The smeared seed used from La on (PBE/def2-SV(P)) now has SmearTemp 10000,
      VerySlowConv, a permanent level shift of 0.5 Eh and up to 1500 cycles. With the
      old settings it never converged for Tm and Lu, so those searches had no
      smeared starts; now it converges in under a minute, and for Tm it found a
      solution 1.3 kJ/mol lower in def2-TZVP. Seeds that already ran keep their
      input.

2026.9.28 -- Bugfix: updating never replaces a database with local changes
    * ``seamm-thermochemistry-installer update`` -- run by every
      ``seamm-manager update`` -- downloaded the published database over the local
      one, so curated changes were lost. It now replaces the local database only if
      it is exactly one of the published versions (or the copy the installer
      installed). A database with local changes is kept and reported;
      ``update --force`` replaces it anyway.
    * Every replacement first saves the old file as ``thermochemistry.db.bak-<date>``,
      and the download is verified before it replaces anything. Before, a download
      with the wrong checksum deleted the database itself.
    * ``install`` no longer overwrites an existing database, and ``uninstall`` leaves
      one with local changes in place unless given ``--force``.

2026.9.27.1 -- Bugfix: a trial installation cannot replace the shared database
    * In an installation that shares the default installation's codes and data (the
      default for any SEAMM installation other than ``~/SEAMM``, from seamm-manager
      2026.9.27.6), the installer no longer downloads the reference database over the
      shared file, nor deletes it on uninstall; it reports which database the
      installation uses, or that the default installation has none.

2026.9.27 -- The reference database can belong to the installation
    * The default database is now the SEAMM installation's own
      ``Parameters/thermochemistry/thermochemistry.db`` if it has one, then the
      installer-registered database (shared by every installation of the user), then
      the bundled snapshot. A second installation such as ``~/SEAMM_DEV`` therefore
      uses the shared database unless it has its own. Requires seamm-util 2026.9.27.1.
    * Internal: the ORCA atom-energy script uses a smeared start for Z >= 57, resumes
      from compressed outputs, stops its ORCA runs when it is stopped, and redoes runs
      that were killed.

2026.9.25 -- Internal: robust ORCA atom-energy script; no copied Psi4 data
    * Added ``scripts/orca_atom_multistart.py``, which computes ORCA atomic
      reference energies as the lowest-energy SCF solution at the experimental
      multiplicity, from several SCF starts per element, method and basis. A
      single start was found to land in higher solutions (e.g. Bi def2-TZVPD
      24.8 kJ/mol too high, Fe 3d7 4s1 instead of 3d6 4s2). Spin contamination
      is flagged rather than rejected, and ``--rechoose`` re-derives the
      choices from a finished run.
    * ``psi4_step``'s atom-energy CSV is no longer imported when building the
      database: it is ``gaussian_step``'s file with two columns removed, so its
      "psi4" rows were Gaussian numbers. Psi4 atom energies will be added once
      they are computed with Psi4.
    * The README documents the atom reference-energy convention and how the
      ORCA energies are computed.

2026.7.30.1 -- Temperature-dependent formation energies, a shared report, and DOI provenance
    * Added ``formation_enthalpy``/``formation_gibbs_energy``, generalizing
      ``formation_energy`` from the electronic-only, 0 K quantity to a real
      temperature T -- ``DfH(T)`` and ``DfG(T)``, needed to report a proper
      enthalpy/Gibbs energy of formation from a frequency calculation instead of
      the previous ad hoc "0 K + ZPE" shortcut.
    * Added ``ThermoDB.s298_std_state``/``set_s298_std_state`` (schema v2): each
      element's standard-state-phase entropy, needed for ``formation_gibbs_energy``
      -- populated for H and O so far (cited to NIST-JANAF); other elements still
      need the same curation as the rest of the experimental reference data.
    * Added ``format_report``, a shared, citable, per-atom-breakdown text report
      (atomization energy, DfE0, DfH(T), DfG(T), each with the atomic reference
      energies/citations used) -- the one shared replacement for the detailed
      report every consuming code used to duplicate on its own.
    * Added ``ThermoDB.doi``/``set_doi``: a database file can now carry the Zenodo
      DOI of the snapshot it is, so ``format_report`` cites a permanent, citable
      reference instead of just a schema version. ``scripts/publish_to_zenodo.py``
      stamps this in automatically, right before uploading.

2026.7.30 -- Initial release: reference-energy library and Zenodo-backed database
    * Added ``ThermoDB``, a shared SQLite-backed atomic reference-energy database,
      and ``formation_energy``/``atomization_energy`` helpers that turn a raw
      Gaussian, ORCA, Psi4, or VASP total energy into a physically meaningful
      energy or enthalpy of formation, replacing the separate, largely-duplicated
      copies previously carried by ``gaussian_step``, ``psi4_step``, and
      ``vasp_step``.
    * Added the ``seamm-thermochemistry-installer`` console script, which fetches
      the published reference database from Zenodo (checksum-verified) instead of
      bundling it in the package.
    * Added the ``seamm-thermochemistry-import-orca`` console script for importing
      ORCA atom-energy scans, with automatic spin (S^2) sanity checks and a
      configurable policy for resolving duplicate/conflicting entries.
