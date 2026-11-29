use std::collections::BTreeSet;

use super::{arguments_error, some_arguments, Command, CommandOutput};
use crate::error::{Error, Result};
use crate::observation::ObsId;
use crate::session::Session;

pub(super) struct Mask;

impl Command for Mask {
    fn name(&self) -> &str {
        "MASK"
    }

    fn description(&self) -> &str {
        "MASK <n>...: leave observations out of the fit, numbered among those kept on reading"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        some_arguments(self.name(), args)?;
        let ids = observation_ids(self.name(), session, args)?;
        let mut mask = session.mask().clone();
        mask.extend(ids);
        session.replace_mask(mask);
        Ok(CommandOutput::None)
    }
}

pub(super) struct Unmask;

impl Command for Unmask {
    fn name(&self) -> &str {
        "UNMASK"
    }

    fn description(&self) -> &str {
        "UNMASK [<n>...]: return observations to the fit; with no numbers, all of them"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let mask = if args.is_empty() {
            BTreeSet::new()
        } else {
            let ids = observation_ids(self.name(), session, args)?;
            let mut mask = session.mask().clone();
            for id in ids {
                mask.remove(&id);
            }
            mask
        };
        session.replace_mask(mask);
        Ok(CommandOutput::None)
    }
}

// Parses 1-based observation numbers, which count the observations kept on
// reading, and returns the ids of those observations.
fn observation_ids(command: &str, session: &Session, args: &[&str]) -> Result<Vec<ObsId>> {
    let numbers = args
        .iter()
        .map(|text| {
            text.parse::<usize>().map_err(|_| {
                arguments_error(command, &format!("{text:?} is not an observation number"))
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let observations = &session.require_run()?.observations;
    let count = observations.len();
    let bad: Vec<usize> = numbers
        .iter()
        .copied()
        .filter(|n| !(1..=count).contains(n))
        .collect();
    if !bad.is_empty() {
        return Err(Error::MaskOutOfRange {
            numbers: bad,
            count,
        });
    }
    Ok(numbers.iter().map(|n| observations[n - 1].id).collect())
}

#[cfg(test)]
mod tests {
    use super::super::fixtures::{loaded_session, run, temp_file};
    use super::*;

    fn mask(session: &Session) -> Vec<usize> {
        session.mask().iter().map(|id| id.0).collect()
    }

    #[test]
    fn mask_and_unmask_by_number() {
        let mut session = loaded_session();
        run(&mut session, "MASK 4 2 4").unwrap();
        assert_eq!(mask(&session), [2, 4]);
        run(&mut session, "UNMASK 4 1").unwrap();
        assert_eq!(mask(&session), [2]);
        run(&mut session, "MASK 5").unwrap();
        run(&mut session, "unmask").unwrap();
        assert!(session.mask().is_empty());
    }

    #[test]
    fn mask_rejects_bad_numbers_without_masking_any() {
        let mut session = loaded_session();
        let error = run(&mut session, "MASK 1 0 6").unwrap_err();
        assert!(
            matches!(error, Error::MaskOutOfRange { ref numbers, count: 5 } if numbers == &[0, 6]),
            "{error:?}"
        );
        for line in ["MASK 2 x", "MASK -1", "MASK 1.5", "MASK", "UNMASK NaN"] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
        let error = run(&mut session, "UNMASK 9").unwrap_err();
        assert!(matches!(error, Error::MaskOutOfRange { .. }), "{error:?}");
        assert!(session.mask().is_empty());
    }

    // Rows 36 and 37 of synthetic tx-low.dat: stars at 10 and 12 deg
    // elevation. The first is rejected on reading, so MASK 1 masks the
    // second, whose id is 2.
    #[test]
    fn mask_numbers_count_the_observations_kept_on_reading() {
        let text = "synthetic pointing data
+39 00 26 2026 11 24 10.00 1.00 231.65 0.50 0.5500 0.0065
00 01 58.3866 +58 02 49.032 00 03 11.4803 +58 23 06.088  10 06.807
20 22 55.1624 +59 53 18.010 08 22 25.7500 +119 55 58.805  10 24.145
";
        let path = temp_file("low.dat", text);
        let mut session = Session::default();
        run(&mut session, &format!("INDAT {}", path.display())).unwrap();
        run(&mut session, "MASK 1").unwrap();
        assert_eq!(mask(&session), [2]);
        assert!(matches!(
            run(&mut session, "MASK 2"),
            Err(Error::MaskOutOfRange { count: 1, .. })
        ));
        run(&mut session, "UNMASK 1").unwrap();
        assert!(session.mask().is_empty());
    }

    #[test]
    fn mask_needs_observations() {
        let mut session = Session::default();
        let error = run(&mut session, "MASK 1").unwrap_err();
        assert!(matches!(error, Error::NoObservations), "{error:?}");
        run(&mut session, "UNMASK").unwrap();
    }
}
