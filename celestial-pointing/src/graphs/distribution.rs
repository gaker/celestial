// GDIST's data: a histogram of each residual component.

use crate::error::Result;
use crate::model::Model;
use crate::observation::ReducedSet;

use super::{listing_rows, round_up_125, Component};

// The components GDIST plots: east-west, north-south, left-right, up-down
// and the total.
pub(crate) const DISTRIBUTION_COMPONENTS: [Component; 5] = [
    Component::EastWest,
    Component::Declination,
    Component::LeftRight,
    Component::ZenithDistance,
    Component::Total,
];

// The most bins a histogram has.
const MAX_BINS: usize = 12;

// One component's values in arcseconds, in observation order, their mean
// and standard deviation about the mean (dividing by the number of values),
// and their histogram: `counts` holds the number of values in each of the
// equal bins from `low` to `high`. A value equal to `high` counts in the
// last bin.
#[derive(Debug, Clone, PartialEq)]
pub struct Distribution {
    pub component: Component,
    pub values: Vec<f64>,
    pub mean: f64,
    pub sd: f64,
    pub low: f64,
    pub high: f64,
    pub counts: Vec<usize>,
}

// `range` bounds every histogram: the signed components are binned from
// -range to +range and the total from 0 to +range.
#[derive(Debug, Clone, PartialEq)]
pub struct DistributionGraph {
    pub range: f64,
    pub distributions: Vec<Distribution>,
}

// The histograms share one range, the 1-2-5 rounding of the largest
// |value| of any component, so that they compare by eye. Each has
// `bin_count` bins.
pub(crate) fn distributions(reduced: &ReducedSet, model: &Model) -> Result<DistributionGraph> {
    let rows = listing_rows(reduced, model)?;
    let columns: Vec<(Component, Vec<f64>)> = DISTRIBUTION_COMPONENTS
        .iter()
        .map(|&component| {
            (
                component,
                rows.iter().map(|row| component.of(row)).collect(),
            )
        })
        .collect();
    let largest = columns
        .iter()
        .flat_map(|(_, values)| values.iter().map(|v| libm::fabs(*v)))
        .fold(0.0, libm::fmax);
    let range = round_up_125(largest);
    let bins = bin_count(rows.len());
    let distributions = columns
        .into_iter()
        .map(|(component, values)| {
            let low = if component == Component::Total {
                0.0
            } else {
                -range
            };
            distribution(component, values, low, range, bins)
        })
        .collect();
    Ok(DistributionGraph {
        range,
        distributions,
    })
}

// Sturges' rule, ceil(log2 n) + 1, at most MAX_BINS; 1 for n of 0 or 1.
pub(crate) fn bin_count(n: usize) -> usize {
    let ceil_log2 = (usize::BITS - n.saturating_sub(1).leading_zeros()) as usize;
    (ceil_log2 + 1).min(MAX_BINS)
}

fn distribution(
    component: Component,
    values: Vec<f64>,
    low: f64,
    high: f64,
    bins: usize,
) -> Distribution {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let variance = values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n;
    let width = (high - low) / bins as f64;
    let mut counts = vec![0; bins];
    for value in &values {
        let index = libm::floor(libm::fmax((value - low) / width, 0.0)) as usize;
        counts[index.min(bins - 1)] += 1;
    }
    Distribution {
        component,
        values,
        mean,
        sd: libm::sqrt(variance),
        low,
        high,
        counts,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sturges_bins_up_to_twelve() {
        let counts: Vec<usize> = [0, 1, 2, 3, 4, 5, 98, 218, 2048, 2049, 100_000]
            .into_iter()
            .map(bin_count)
            .collect();
        assert_eq!(counts, [1, 1, 2, 3, 3, 4, 8, 9, 12, 12, 12]);
    }

    // Bins of width 1 from -2 to 2: -1 in the second, 0 and 0.5 in the
    // third, 2 at the top edge in the last.
    #[test]
    fn values_fall_in_equal_bins() {
        let d = distribution(Component::EastWest, vec![-1.0, 0.0, 0.5, 2.0], -2.0, 2.0, 4);
        assert_eq!(d.counts, [0, 1, 2, 1]);
        assert_eq!(d.mean, 0.375);
        assert_eq!(d.sd, libm::sqrt(4.6875 / 4.0));
        assert_eq!([d.low, d.high], [-2.0, 2.0]);
    }

    #[test]
    fn histograms_share_one_range() {
        use crate::astrometry::Refraction;
        use crate::commands::fixtures::CGXL_EXCERPT;
        use crate::listing::residual_listing;
        use crate::model::model_from_names;
        use crate::observation::reduced_from_indat;
        use celestial_core::constants::ARCSEC_TO_RAD;

        let refraction = Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap();
        let reduced = reduced_from_indat(CGXL_EXCERPT, refraction);
        let mut terms = model_from_names(&["IH", "ID"]);
        terms[0].value = -18808.9;
        terms[1].value = -3443.5;
        let model = Model::new(terms).unwrap();
        let rows = residual_listing(&reduced, &model).unwrap();
        let graph = distributions(&reduced, &model).unwrap();
        let largest = DISTRIBUTION_COMPONENTS
            .iter()
            .flat_map(|c| rows.iter().map(move |r| libm::fabs(c.of(r))))
            .fold(0.0, libm::fmax);
        assert_eq!(graph.range, round_up_125(largest));
        let codes: String = graph
            .distributions
            .iter()
            .map(|d| d.component.code())
            .collect();
        assert_eq!(codes, "XDSZR");
        for d in &graph.distributions {
            let expected: Vec<f64> = rows.iter().map(|r| d.component.of(r)).collect();
            assert_eq!(d.values, expected);
            assert_eq!(d.counts.len(), 4);
            assert_eq!(d.counts.iter().sum::<usize>(), 5);
            assert_eq!(d.high, graph.range);
            let low = if d.component == Component::Total {
                0.0
            } else {
                -graph.range
            };
            assert_eq!(d.low, low);
        }
    }
}
