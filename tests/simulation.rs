use seqgen::model::{Layout, Sequence};
use seqgen::profile::{self, Case, Error};
use seqgen::simulate;
use std::collections::BTreeMap;
use std::path::PathBuf;

fn fixture() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/assay.json")
}
fn layout() -> Layout {
    Layout::load(&fixture(), 0, &BTreeMap::new()).unwrap()
}
fn case(error: Error) -> Case {
    Case {
        read: "R1".into(),
        fraction: 1.0,
        error,
    }
}
fn rc(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|b| b"TGCA"[b"ACGT".iter().position(|x| x == b).unwrap()])
        .collect()
}
fn baseline(layout: &Layout) -> simulate::Molecules {
    let mut result = layout.realize(&mut seqgen::rng(42, "test", 0));
    for segment in &layout.segments["dna"] {
        if matches!(segment.sequence, Sequence::Random(_)) {
            result.get_mut("dna").unwrap()[segment.start..segment.stop].fill(b'A');
        }
        if matches!(segment.sequence, Sequence::Onlist(_)) {
            result.get_mut("dna").unwrap()[segment.start..segment.stop].fill(b'A');
        }
    }
    result
}

#[test]
fn perfect_reads_share_the_source_molecule_and_obey_the_design() {
    let layout = layout();
    for seed in 0..20 {
        let molecules = layout.realize(&mut seqgen::rng(seed, "baseline", 0));
        let result = simulate::perfect(&layout, &molecules).unwrap();
        let r1 = result.reads[0].sequence.as_bytes();
        let r2 = result.reads[1].sequence.as_bytes();
        assert_eq!(r1, &molecules["dna"][16..40]);
        assert_eq!(r2, rc(r1));
        assert_eq!(&r1[4..10], b"GATTAC");
        assert_eq!(&r1[14..20], b"TGCATG");
        for interval in [10..14, 20..24] {
            assert!([b"AAAA", b"CCGT", b"TGCA"].contains(&r1[interval].try_into().unwrap()));
        }
        assert!(result.reads.iter().all(|r| !r.changed));
    }
}

#[test]
fn declared_offsets_are_not_simulated_shifts_or_flanks() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("spec.json");
    std::fs::copy(
        fixture().with_file_name("barcodes.txt"),
        dir.path().join("barcodes.txt"),
    )
    .unwrap();
    let mut spec: serde_json::Value =
        serde_json::from_slice(&std::fs::read(fixture()).unwrap()).unwrap();
    spec["seqspec_version"] = "0.6.0".into();
    spec["sequence_spec"][0]["offset"] = 1.into();
    spec["sequence_spec"][1]["offset"] = 2.into();
    let load = |value: &serde_json::Value, flank_length| {
        std::fs::write(&path, serde_json::to_vec(value).unwrap()).unwrap();
        Layout::load(&path, flank_length, &BTreeMap::new())
    };
    let layout = load(&spec, 0).unwrap();
    let molecules = layout.realize(&mut seqgen::rng(23, "baseline", 0));
    let result = simulate::perfect(&layout, &molecules).unwrap();
    assert_eq!(
        result.reads[0].sequence.as_bytes(),
        &molecules["dna"][17..41]
    );
    assert_eq!(
        result.reads[1].sequence.as_bytes(),
        rc(&molecules["dna"][14..38])
    );
    assert_eq!(result.reads[1].geometry.offset, 2);
    assert_eq!(result.reads[1].geometry.start_shift, 0);
    assert!(result.reads.iter().all(|r| !r.changed));
    let mut shift = case(Error::StartShift { bases: -1 });
    shift.read = "R2".into();
    let shifted = simulate::apply(
        &layout,
        &molecules,
        &molecules,
        &shift,
        &mut seqgen::rng(1, "test", 0),
    )
    .unwrap();
    assert_eq!(
        shifted.reads[1].sequence.as_bytes(),
        rc(&molecules["dna"][15..39])
    );
    assert_eq!(shifted.reads[1].geometry.start_shift, -1);
    assert_eq!(shifted.reads[1].geometry.offset, 2);
    let p = &mut spec["library_spec"][0]["regions"][1];
    p["sequence_type"] = "joined".into();
    p["regions"] = serde_json::json!(["AC", "GT"]
        .iter()
        .enumerate()
        .map(|(i, seq)| {
            serde_json::json!({"region_id": format!("piece{i}"), "region_type": "primer",
            "name": "primer piece", "sequence_type": "fixed", "sequence": seq,
            "min_len": 2, "max_len": 2, "regions": []})
        })
        .collect::<Vec<_>>());
    assert_eq!(load(&spec, 0).unwrap().reads[0], layout.reads[0]);
    spec["sequence_spec"][1]["offset"] = 16.into();
    assert_eq!(load(&spec, 0).unwrap().reads[1].window().unwrap(), (0, 24));
    spec["sequence_spec"][1]["offset"] = 17.into();
    assert!(load(&spec, 100).unwrap_err().to_string().contains("offset"));
}

#[test]
fn molecule_edits_match_independent_string_oracles_on_both_strands() {
    let layout = layout();
    let molecules = baseline(&layout);
    let source = &molecules["dna"];
    let cases: Vec<(Error, usize, usize, Vec<u8>)> = vec![
        (
            Error::Substitution {
                region: "L1".into(),
                offset: 0,
            },
            20,
            21,
            b"T".to_vec(),
        ),
        (
            Error::IncorrectBarcode {
                region: "BC1".into(),
            },
            26,
            30,
            b"AAAC".to_vec(),
        ),
        (
            Error::Insertion {
                region: "L1".into(),
                offset: 2,
                base: "C".into(),
            },
            22,
            22,
            b"C".to_vec(),
        ),
        (
            Error::Deletion {
                region: "L1".into(),
                offset: 2,
            },
            22,
            23,
            vec![],
        ),
        (
            Error::MultiBaseInsertion {
                before: "BC1".into(),
                sequence: "ACGTACGT".into(),
            },
            26,
            26,
            b"ACGTACGT".to_vec(),
        ),
        (
            Error::MultiBaseDeletion {
                region: "BC1".into(),
            },
            26,
            30,
            vec![],
        ),
        (
            Error::RegionSwap {
                first: "L1".into(),
                second: "BC1".into(),
            },
            20,
            30,
            b"AAAAGATTAC".to_vec(),
        ),
        (
            Error::RegionReverseComplement {
                region: "L1".into(),
            },
            20,
            26,
            b"GTAATC".to_vec(),
        ),
        (
            Error::RegionDuplication {
                region: "BC1".into(),
            },
            30,
            30,
            b"AAAA".to_vec(),
        ),
    ];
    for (error, start, stop, inserted) in cases {
        let mut edited = source[..start].to_vec();
        edited.extend(&inserted);
        edited.extend(&source[stop..]);
        let delta = inserted.len() as isize - (stop - start) as isize;
        let expected_r1 = edited[16..40].to_vec();
        let expected_r2 = rc(&edited[(16isize + delta) as usize..(40isize + delta) as usize]);
        for read in ["R1", "R2"] {
            let mut case = case(error.clone());
            case.read = read.into();
            let result = simulate::apply(
                &layout,
                &molecules,
                &molecules,
                &case,
                &mut seqgen::rng(1, "edit", 0),
            )
            .unwrap();
            assert_eq!(
                result.reads[0].sequence.as_bytes(),
                expected_r1,
                "{} target {read}",
                case.error.kind()
            );
            assert_eq!(
                result.reads[1].sequence.as_bytes(),
                expected_r2,
                "{} target {read}",
                case.error.kind()
            );
            assert_eq!(
                result.reads[1].geometry.primer_start,
                (40isize + delta) as usize
            );
            assert_eq!(
                result.edit.as_ref().unwrap().removed.as_bytes(),
                &source[start..stop]
            );
            assert_eq!(result.edit.as_ref().unwrap().inserted.as_bytes(), inserted);
        }
    }
}

#[test]
fn read_geometry_and_source_errors_match_expected_sequences() {
    let layout = layout();
    let molecules = baseline(&layout);
    let source = &molecules["dna"];
    let mut donor = molecules.clone();
    donor.get_mut("dna").unwrap()[26..30].copy_from_slice(b"CCGT");
    let cases = vec![
        (Error::ReadReverseComplement, rc(&source[16..40])),
        (Error::StartShift { bases: 1 }, source[17..41].to_vec()),
        (Error::Truncation { length: 12 }, source[16..28].to_vec()),
        (
            Error::Chimera { junction: 8 },
            [&source[16..24], &donor["dna"][24..40]].concat(),
        ),
        (
            Error::AlternatePrimer {
                primer: "Palt".into(),
            },
            source[44..68].to_vec(),
        ),
    ];
    for (error, expected) in cases {
        let result = simulate::apply(
            &layout,
            &molecules,
            &donor,
            &case(error),
            &mut seqgen::rng(42, "test", 0),
        )
        .unwrap();
        assert_eq!(result.reads[0].sequence.as_bytes(), expected);
        assert_eq!(result.reads[1].sequence.as_bytes(), rc(&source[16..40]));
        assert!(result.edit.is_none());
    }
    let result = simulate::apply(
        &layout,
        &molecules,
        &donor,
        &case(Error::ForeignRead),
        &mut seqgen::rng(42, "test", 0),
    )
    .unwrap();
    assert_eq!(result.reads[0].sequence.len(), 24);
    assert!(result.reads[0]
        .sequence
        .bytes()
        .all(|b| b"ACGT".contains(&b)));
    assert_eq!(
        result.reads[0].sources[0].source,
        "synthetic-uniform-foreign"
    );
}

#[test]
fn negative_projection_keeps_physical_primer_and_read_oriented_shift() {
    let layout = layout();
    let molecules = baseline(&layout);
    for (error, expected) in [
        (
            Error::StartShift { bases: 1 },
            rc(&molecules["dna"][15..39]),
        ),
        (
            Error::StartShift { bases: -1 },
            rc(&molecules["dna"][17..41]),
        ),
        (
            Error::Truncation { length: 12 },
            rc(&molecules["dna"][28..40]),
        ),
    ] {
        let mut case = case(error);
        case.read = "R2".into();
        let result = simulate::apply(
            &layout,
            &molecules,
            &molecules,
            &case,
            &mut seqgen::rng(1, "test", 0),
        )
        .unwrap();
        assert_eq!(result.reads[1].sequence.as_bytes(), expected);
        assert_eq!(result.reads[1].geometry.primer_start, 40);
        assert_eq!(
            result.reads[0].sequence.as_bytes(),
            &molecules["dna"][16..40]
        );
    }
}

#[test]
fn alternate_primer_uses_a_different_window_not_same_window_reverse_complement() {
    let layout = Layout::load(&fixture(), 32, &BTreeMap::new()).unwrap();
    let molecules = baseline(&layout);
    let case = Case {
        read: "R2".into(),
        fraction: 1.0,
        error: Error::AlternatePrimer {
            primer: "P1".into(),
        },
    };
    let result = simulate::apply(
        &layout,
        &molecules,
        &molecules,
        &case,
        &mut seqgen::rng(1, "test", 0),
    )
    .unwrap();
    assert_eq!(
        result.reads[1].sequence.as_bytes(),
        rc(&molecules["dna"][20..44])
    );
    assert_eq!(result.reads[1].geometry.primer, "P1");
    assert!(result.reads[1].geometry.negative);
}

#[test]
fn builtin_profile_has_all_fifteen_on_a_suitable_assay() {
    let (cases, skipped) = profile::known_errors(&layout(), 0.1);
    assert!(skipped.is_empty(), "{skipped:?}");
    assert_eq!(
        cases.iter().map(|c| c.error.kind()).collect::<Vec<_>>(),
        profile::KINDS
    );
    for case in cases {
        assert!(case.error.operator_id().starts_with("ERR:operator:"));
    }
}

#[test]
fn automatic_alternates_require_a_declared_read_site_in_the_same_modality() {
    let mut layout = layout();
    // Palt is a fixed primer sequence inside this molecule, but no longer a read start.
    layout.reads[1].modality = "other".into();
    layout
        .segments
        .insert("other".into(), layout.segments["dna"].clone());
    let (cases, skipped) = profile::known_errors(&layout, 0.1);
    assert!(!cases
        .iter()
        .any(|c| matches!(c.error, Error::AlternatePrimer { .. })));
    assert!(skipped.iter().any(|s| s.kind == "alternate-primer"));

    let explicit = case(Error::AlternatePrimer {
        primer: "Palt".into(),
    });
    profile::validate_case(&layout, &explicit).unwrap();
}

#[test]
fn retained_primer_requires_explicit_selection() {
    let tmp = tempfile::tempdir().unwrap();
    let mut spec: serde_json::Value =
        serde_json::from_slice(&std::fs::read(fixture()).unwrap()).unwrap();
    let regions = &mut spec["library_spec"][0]["regions"];
    regions[3]["region_type"] = serde_json::json!(["RGN:technical:primer"]);
    regions[5]["region_type"] = "not_a_primer".into();
    let path = tmp.path().join("assay.json");
    std::fs::write(&path, spec.to_string()).unwrap();
    std::fs::copy(
        fixture().with_file_name("barcodes.txt"),
        tmp.path().join("barcodes.txt"),
    )
    .unwrap();
    let layout = Layout::load(&path, 0, &BTreeMap::new()).unwrap();
    let (cases, _) = profile::known_errors(&layout, 0.1);
    assert!(cases
        .iter()
        .any(|c| matches!(&c.error, Error::AlternatePrimer { primer } if primer == "Palt")));
    let explicit = |primer: &str| {
        case(Error::AlternatePrimer {
            primer: primer.into(),
        })
    };
    profile::validate_case(&layout, &explicit("L1")).unwrap();
    assert!(profile::validate_case(&layout, &explicit("L2")).is_err());
}

#[test]
fn builtin_profile_records_unavailable_error_types() {
    let mut layout = layout();
    layout.reads.retain(|read| read.id == "R1");
    for segment in layout.segments.get_mut("dna").unwrap() {
        if matches!(segment.sequence, Sequence::Onlist(_)) {
            segment.sequence = Sequence::Random(segment.stop - segment.start);
        }
    }
    let (cases, skipped) = profile::known_errors(&layout, 0.1);
    assert_eq!(cases.len() + skipped.len(), 15);
    for kind in ["incorrect-barcode", "alternate-primer"] {
        assert!(!cases.iter().any(|case| case.error.kind() == kind));
        assert!(skipped
            .iter()
            .any(|entry| entry.kind == kind && !entry.reason.is_empty()));
    }
}

#[test]
fn alternate_primer_requires_available_sequence_or_explicit_flanks() {
    let case = case(Error::AlternatePrimer {
        primer: "P2".into(),
    });
    assert!(profile::validate_case(&layout(), &case).is_err());
    let layout = Layout::load(&fixture(), 16, &BTreeMap::new()).unwrap();
    profile::validate_case(&layout, &case).unwrap();
    let molecules = layout.realize(&mut seqgen::rng(42, "baseline", 0));
    let result = simulate::apply(
        &layout,
        &molecules,
        &molecules,
        &case,
        &mut seqgen::rng(42, "edit", 0),
    )
    .unwrap();
    assert_eq!(
        result.reads[0].sequence.as_bytes(),
        &molecules["dna"][84..108]
    );
}

#[test]
fn unsupported_targets_fail_and_nonobservable_edits_are_not_forced_to_change() {
    let layout = layout();
    for error in [
        Error::AlternatePrimer {
            primer: "L1".into(),
        },
        Error::AlternatePrimer {
            primer: "P1".into(),
        },
        Error::IncorrectBarcode {
            region: "L1".into(),
        },
        Error::Deletion {
            region: "L1".into(),
            offset: usize::MAX,
        },
        Error::Insertion {
            region: "L1".into(),
            offset: 0,
            base: "AA".into(),
        },
        Error::RegionSwap {
            first: "L1".into(),
            second: "BC2".into(),
        },
        Error::MultiBaseDeletion {
            region: "Palt".into(),
        },
        Error::Truncation { length: 0 },
        Error::Chimera { junction: 24 },
        Error::StartShift { bases: i64::MIN },
    ] {
        assert!(
            profile::validate_case(&layout, &case(error.clone())).is_err(),
            "{error:?}"
        );
    }
    let molecules = baseline(&layout);
    let result = simulate::apply(
        &layout,
        &molecules,
        &molecules,
        &case(Error::Chimera { junction: 8 }),
        &mut seqgen::rng(0, "test", 0),
    )
    .unwrap();
    assert!(!result.reads[0].changed);
    assert_eq!(result.reads[0].sources.len(), 2);
    assert!(result.donor_molecules.is_some());
}

#[test]
fn complete_barcode_universe_and_unknown_profile_fields_are_rejected() {
    assert!(
        seqgen::model::offlist(&[b"A".to_vec(), b"C".to_vec(), b"G".to_vec(), b"T".to_vec()])
            .is_err()
    );
    assert!(serde_yaml::from_str::<profile::Profile>(
        "errors: [{read: R1, error: {type: truncation, length: 4, typo: 1}}]"
    )
    .is_err());
    assert!(serde_yaml::from_str::<profile::Profile>(
        "errors: [{read: R1, fraciton: 1, error: {type: foreign-read}}]"
    )
    .is_err());
    let mut invalid = case(Error::ForeignRead);
    invalid.fraction = f64::NAN;
    assert!(profile::validate_case(&layout(), &invalid).is_err());
}
