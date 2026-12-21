use super::*;

const GROUND: [[f32; 2]; 5] = [[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]];
const BANKS: [f32; 2] = [20., 80.];
const MANNING: [[f32; 2]; 3] = [[0., 0.05], [20., 0.035], [80., 0.06]];

fn authored(
    points: &[[f32; 2]],
    banks: [f32; 2],
    roughness: &[[f32; 2]],
    coefficients: [Option<f32>; 2],
) -> Vec<&'static str> {
    let rounded = points.iter().copied().map(x_pair).collect::<Vec<_>>();
    let mut reasons = Vec::new();
    check_section_data_errors(
        points,
        &rounded,
        banks,
        "Horiz Mann n",
        roughness,
        coefficients,
        &mut reasons,
    );
    reasons
}

#[test]
fn authored_banks_distinguish_unset_stations_and_bad_order() {
    let check = |banks| authored(&GROUND, banks, &MANNING, [Some(0.1), Some(0.3)]);
    let left = "unset left bank station is a data error";
    let right = "unset right bank station is a data error";
    assert_eq!(check([f32::MAX, 80.]), [left]);
    assert_eq!(check([20., f32::MAX]), [right]);
    assert_eq!(check([f32::MAX, f32::NAN]), [left, right]);
    for banks in [[20., 20.], [80., 20.]] {
        assert_eq!(
            check(banks),
            ["left bank station must precede the right bank station"]
        );
    }
    assert!(check(BANKS).is_empty());
    assert!(check([0., 100.]).is_empty());
}

#[test]
fn authored_coefficients_report_each_unset_value() {
    let check = |coefficients| authored(&GROUND, BANKS, &MANNING, coefficients);
    let contraction = "unset contraction coefficient is a data error";
    let expansion = "unset expansion coefficient is a data error";
    assert!(check([Some(0.1), Some(0.3)]).is_empty());
    assert_eq!(check([Some(f32::MAX), Some(0.3)]), [contraction]);
    assert_eq!(check([Some(0.1), Some(f32::MAX)]), [expansion]);
    assert_eq!(
        check([Some(f32::MAX), Some(f32::MAX)]),
        [contraction, expansion]
    );
}

#[test]
fn horizontal_roughness_cap_counts_usable_rows() {
    let check = |rows: &[[f32; 2]]| authored(&GROUND, BANKS, rows, [None; 2]);
    assert_eq!(check(&[]), ["missing Manning's n and friction-height data"]);
    let mut rows = (0..20).map(|i| [5. * i as f32, 0.04]).collect::<Vec<_>>();
    assert!(check(&rows).is_empty());
    rows.push([100., 0.]);
    for placeholder in [0., -1.] {
        rows[20][1] = placeholder;
        assert_eq!(drop_unused_manning_rows(rows.clone(), &GROUND).len(), 20);
        assert!(check(&rows).is_empty());
    }
    rows[20][1] = 0.04;
    assert_eq!(
        check(&rows),
        ["more than 20 authored horizontal Manning's n rows is a data error"]
    );
    rows.pop();
    rows[0][0] = -1.;
    assert_eq!(
        check(&rows),
        ["horizontal Manning's n table not starting at first station is a HEC-RAS data error"]
    );
}

#[test]
fn authored_ground_checks_empty_decreasing_and_wall_profiles() {
    let check = |points: &[[f32; 2]], banks| authored(points, banks, &MANNING, [None; 2]);
    assert_eq!(
        check(&[], BANKS),
        ["missing cross-section station-elevation profile"]
    );
    assert_eq!(
        authored(&[[20., 2.]], [20., 20.], &[[20., 0.04]], [None; 2]),
        ["left bank station must precede the right bank station"]
    );
    let profile = |inside: &[[f32; 2]]| [&GROUND[..2], inside, &GROUND[3..]].concat();
    let decrease = profile(&[[40., 10.], [39., 9.]]);
    assert_eq!(
        check(&decrease, BANKS),
        ["decreasing cross-section stations are a HEC-RAS data error"]
    );
    let duplicate = "consecutive duplicate station-elevation points are a HEC-RAS data error";
    assert_eq!(
        check(&profile(&[[50., 12_340_000.], [50., 12_340_001.]]), BANKS),
        [duplicate]
    );
    let dip = profile(&[[50., 8.], [50., 2.], [50., 7.]]);
    assert_eq!(
        check(&dip, BANKS),
        ["zero-width vertical wall spike or dip is a HEC-RAS data error"]
    );
    for z in [[10., 15., 15.], [15., 15., 10.]] {
        assert_eq!(check(&profile(&z.map(|z| [50., z])), BANKS), [duplicate]);
    }
    for wall in [
        [[50., 15.], [50., 12.], [50., 10.]],
        [[49., 10.], [50., 15.], [50., 10.]],
        [[49., 10.], [49., 15.], [50., 10.]],
    ] {
        assert!(check(&profile(&wall), BANKS).is_empty());
    }
    let high = [
        [12_000_000., 10.],
        [12_340_000., 15.],
        [12_340_001., 12.],
        [12_340_002., 10.],
        [12_440_000., 6.],
        [12_600_000., 10.],
    ];
    assert!(
        authored(
            &high,
            [12_000_000., 12_440_000.],
            &[[12_000_000., 0.04]],
            [None; 2]
        )
        .is_empty()
    );
}

fn levee(station: f32) -> Levee {
    Levee {
        station,
        elevation: 11.,
    }
}

#[test]
fn authored_levees_skip_unset_banks_and_refuse_strict_reversal() {
    let check = |banks, levees, points, blocks| {
        let mut reasons = Vec::new();
        check_levee_and_point_limits(banks, levees, points, blocks, &mut reasons);
        reasons
    };
    let bank_error = "levee station past the opposite bank is a HEC-RAS data error";
    for station in [20., 19.] {
        assert_eq!(
            check(BANKS, [None, Some(levee(station))], 5, 0),
            [bank_error]
        );
        assert!(check([f32::MAX, 80.], [None, Some(levee(station))], 5, 0).is_empty());
    }
    for station in [80., 81.] {
        assert_eq!(
            check(BANKS, [Some(levee(station)), None], 5, 0),
            [bank_error]
        );
        assert!(check([20., f32::MAX], [Some(levee(station)), None], 5, 0).is_empty());
    }
    let pair = |a, b| [Some(levee(a)), Some(levee(b))];
    assert!(check(BANKS, pair(30., 60.), 5, 0).is_empty());
    assert!(check(BANKS, pair(50., 50.), 5, 0).is_empty());
    assert_eq!(
        check(BANKS, pair(60., 30.), 5, 0),
        ["left levee station exceeds the right levee station"]
    );
    assert!(check(BANKS, [None; 2], 500, 0).is_empty());
    for (ground, blocks, levees) in [
        (500, 0, [None; 2]),
        (496, 1, [None; 2]),
        (499, 0, [Some(levee(10.)), None]),
        (490, 2, pair(10., 90.)),
        (494, 1, pair(10., 90.)),
    ] {
        assert!(check(BANKS, levees, ground, blocks).is_empty());
        assert_eq!(
            check(BANKS, levees, ground + 1, blocks),
            [
                "more than 500 station-elevation, obstruction and levee points is a HEC-RAS data error"
            ]
        );
    }
}

fn ineffective(left: f32, right: f32) -> IneffectiveBlock {
    IneffectiveBlock {
        left,
        right,
        elevation: 8.,
        permanent: false,
    }
}

#[test]
fn normal_ineffective_limits_compare_stored_banks_asymmetrically() {
    let check = |blocks: &[IneffectiveBlock], banks| {
        let mut reasons = Vec::new();
        check_ineffective_data_errors(0, blocks, banks, Some((0., 100.)), &mut reasons);
        reasons
    };
    assert!(check(&[], BANKS).is_empty());
    for limits in [[ineffective(0., 35.)], [ineffective(65., 100.)]] {
        assert!(check(&limits, BANKS).is_empty());
    }
    assert!(check(&[ineffective(0., 35.), ineffective(65., 100.)], BANKS).is_empty());
    let left_past = "Normal left ineffective-flow limit at or past the right bank is a data error";
    let right_past = "Normal right ineffective-flow limit at or past the left bank is a data error";
    assert!(check(&[ineffective(0., 79.)], BANKS).is_empty());
    assert!(check(&[ineffective(21., 100.)], BANKS).is_empty());
    for (left, right) in [(80., 20.), (81., 19.)] {
        assert_eq!(check(&[ineffective(0., left)], BANKS), [left_past]);
        assert_eq!(check(&[ineffective(right, 100.)], BANKS), [right_past]);
    }
    for (blocks, banks, expected) in [
        (
            [ineffective(65., 100.)],
            [f32::MAX, 80.],
            vec![right_past, "unset left bank station is a data error"],
        ),
        (
            [ineffective(35., 100.)],
            [f32::NAN, 80.],
            vec!["unset left bank station is a data error"],
        ),
        (
            [ineffective(0., 85.)],
            [20., f32::MAX],
            vec!["unset right bank station is a data error"],
        ),
        (
            [ineffective(f32::MAX, 100.)],
            [f32::MAX, 80.],
            vec!["unset left bank station is a data error"],
        ),
    ] {
        let mut reasons = check(&blocks, banks);
        reasons.extend(authored(&GROUND, banks, &MANNING, [None; 2]));
        assert_eq!(reasons, expected);
    }
    let crossed = [ineffective(0., 51.), ineffective(50., 100.)];
    assert_eq!(
        check(&crossed, BANKS),
        ["Normal ineffective left limit at or past the right limit is a HEC-RAS data error",]
    );
    let mut reasons = Vec::new();
    check_levee_and_point_limits(BANKS, [None; 2], 500, 0, &mut reasons);
    check_ineffective_data_errors(
        0,
        &[ineffective(0., 35.)],
        BANKS,
        Some((0., 100.)),
        &mut reasons,
    );
    assert!(reasons.is_empty());
}

fn obstruction(left: f32, right: f32) -> ObstructionBlock {
    ObstructionBlock {
        left,
        right,
        elevation: 12.,
    }
}

#[test]
fn obstruction_caps_and_authored_order_checks_are_independent() {
    let check = |mode, blocks: &mut [ObstructionBlock]| order_obstructions(mode, blocks);
    for size in [0, 1, 2] {
        assert_eq!(obstruction_count_refusal(1, size), None);
    }
    for (size, reason) in [
        (3, "unsupported obstruction block layout"),
        (20, "unsupported obstruction block layout"),
        (
            21,
            "more than 20 Multiple blocked obstructions is a data error",
        ),
    ] {
        let mut blocks = (0..size)
            .map(|i| obstruction(2. + 4. * i as f32, 3. + 4. * i as f32))
            .collect::<Vec<_>>();
        assert_eq!(check(1, &mut blocks), None);
        assert_eq!(obstruction_count_refusal(1, blocks.len()), Some(reason));
    }
    assert_eq!(check(0, &mut []), None);
    assert_eq!(check(0, &mut [obstruction(0., 30.)]), None);
    assert_eq!(check(0, &mut [obstruction(70., 100.)]), None);
    assert_eq!(
        check(0, &mut [obstruction(0., 49.), obstruction(50., 100.)]),
        None
    );
    assert!(check(0, &mut [obstruction(0., 51.), obstruction(50., 100.)]).is_some());
    assert_eq!(check(1, &mut [obstruction(10., 20.)]), None);
    let mut separated = [obstruction(21., 30.), obstruction(10., 20.)];
    assert_eq!(check(1, &mut separated), None);
    assert_eq!(separated.map(|block| block.left), [10., 21.]);
    let mut overlap = [
        obstruction(12_000_000., 12_340_001.),
        obstruction(12_340_000., 12_540_000.),
    ];
    assert!(check(1, &mut overlap).is_some());
    let mut rounded = overlap.map(|b| obstruction(x_value(b.left), x_value(b.right)));
    assert_eq!(check(1, &mut rounded), None);
    assert_eq!(
        check(
            1,
            &mut [
                obstruction(12_000_000., 12_340_000.),
                obstruction(12_340_001., 12_540_000.)
            ]
        ),
        None
    );
}

#[test]
fn census_ineffective_representation_justifies_the_mode_guard() {
    let raw = |a, b| [ineffective(12_000_000., a), ineffective(b, 12_540_000.)];
    let mut disjoint = raw(12_340_000., 12_340_001.);
    let mut overlapping = raw(12_340_001., 12_340_000.);
    assert_eq!(order_blocks(&mut disjoint), None);
    assert!(order_blocks(&mut overlapping).is_some());
    assert_eq!(
        order_blocks(&mut overlapping.map(|b| ineffective(x_value(b.left), x_value(b.right)))),
        None
    );
    assert!(!unsupported_ineffective_mode(2, &[]));
    assert!(unsupported_ineffective_mode(2, &[ineffective(10., 35.)]));
    assert!(!unsupported_ineffective_mode(1, &[ineffective(10., 35.)]));
}

#[test]
fn inactive_roughness_placeholders_are_removed_without_changing_the_active_rows() {
    let active = [[0., 0.04], [40., 0.045], [80., 0.06]];
    for placeholder in [[40., f32::NAN], [100., f32::NAN]] {
        let mut source = active.to_vec();
        let index = if placeholder[0] == 40. {
            1
        } else {
            source.len()
        };
        source.insert(index, placeholder);
        assert_eq!(
            drop_unused_manning_rows(manning_values(&source), &GROUND),
            active
        );
    }
    let mut blank = active;
    blank[1][1] = f32::NAN;
    let retained = drop_unused_manning_rows(manning_values(&blank), &GROUND);
    assert_eq!(retained.len(), blank.len());
    assert!(retained[1][1].is_nan());
}
