const INSERT_EMISSION: f64 = 0.25;
const MISMATCH_EMISSION: f64 = 0.333_333_333_33;

pub(super) struct AlignmentError;

type Result<T> = std::result::Result<T, AlignmentError>;

#[derive(Default)]
pub(super) struct GlocalAligner {
    forward: Vec<f64>,
    backward: Vec<f64>,
    scales: Vec<f64>,
    error_probabilities: Vec<f64>,
    states: Vec<i32>,
    posterior_qualities: Vec<u8>,
}

impl GlocalAligner {
    pub(super) fn states(&self) -> &[i32] {
        &self.states
    }

    pub(super) fn posterior_qualities(&self) -> &[u8] {
        &self.posterior_qualities
    }

    pub(super) fn align(
        &mut self,
        reference: &[u8],
        query: &[u8],
        qualities: &[u8],
        gap_open: f64,
        gap_extend: f64,
        requested_bandwidth: usize,
    ) -> Result<()> {
        let query_len = query.len();
        let reference_len = reference.len();
        if query_len == 0 || reference_len == 0 {
            return Err(AlignmentError);
        }

        let bandwidth = reference_len
            .max(query_len)
            .min(requested_bandwidth)
            .max(reference_len.abs_diff(query_len));
        let band_width = bandwidth
            .checked_mul(2)
            .and_then(|n| n.checked_add(1))
            .ok_or(AlignmentError)?;
        let row_width = band_width
            .min(reference_len)
            .checked_mul(3)
            .and_then(|n| n.checked_add(6))
            .ok_or(AlignmentError)?;
        let matrix_len = query_len
            .checked_add(1)
            .and_then(|n| n.checked_mul(row_width))
            .ok_or(AlignmentError)?;

        resize_zeroed(&mut self.forward, matrix_len);
        resize_zeroed(&mut self.backward, matrix_len);
        resize_zeroed(&mut self.scales, query_len + 2);
        resize_zeroed(&mut self.error_probabilities, query_len);
        self.states.resize(query_len, 0);
        self.posterior_qualities.resize(query_len, 0);
        for (probability, &quality) in self.error_probabilities.iter_mut().zip(qualities) {
            *probability = 10f64.powf(-f64::from(quality) / 10.0);
        }

        let start_match = 1.0 / (2.0 * query_len as f64 + 2.0);
        let start_insert = start_match;
        let transitions = [
            (1.0 - 2.0 * gap_open) * (1.0 - start_match),
            gap_open * (1.0 - start_match),
            gap_open * (1.0 - start_match),
            (1.0 - gap_extend) * (1.0 - start_insert),
            gap_extend * (1.0 - start_insert),
            0.0,
            1.0 - gap_extend,
            0.0,
            gap_extend,
        ];
        let begin_match = (1.0 - gap_open) / reference_len as f64;
        let begin_insert = gap_open / reference_len as f64;

        let origin = band_index(bandwidth, 0, 0);
        self.forward[origin] = 1.0;
        self.scales[0] = 1.0;

        let first_end = reference_len.min(bandwidth + 1);
        let mut sum = 0.0;
        for k in 1..=first_end {
            let u = band_index(bandwidth, 1, k);
            let emission = emission(reference[k - 1], query[0], self.error_probabilities[0]);
            self.forward[row_width + u] = emission * begin_match;
            self.forward[row_width + u + 1] = INSERT_EMISSION * begin_insert;
            sum += self.forward[row_width + u] + self.forward[row_width + u + 1];
        }
        self.scales[1] = sum;

        for i in 2..=query_len {
            let begin = 1.max(i.saturating_sub(bandwidth));
            let end = reference_len.min(i + bandwidth);
            let row = i * row_width;
            let previous = (i - 1) * row_width;
            let scale = reciprocal(self.scales[i - 1])?;
            let mut sum = 0.0;
            for k in begin..=end {
                let u = band_index(bandwidth, i, k);
                let diagonal = band_index(bandwidth, i - 1, k - 1);
                let insertion = band_index(bandwidth, i - 1, k);
                let deletion = band_index(bandwidth, i, k - 1);
                let emission = emission(
                    reference[k - 1],
                    query[i - 1],
                    self.error_probabilities[i - 1],
                );
                self.forward[row + u] = emission
                    * (transitions[0] * scale * self.forward[previous + diagonal]
                        + transitions[3] * scale * self.forward[previous + diagonal + 1]
                        + transitions[6] * scale * self.forward[previous + diagonal + 2]);
                self.forward[row + u + 1] = INSERT_EMISSION
                    * (transitions[1] * scale * self.forward[previous + insertion]
                        + transitions[4] * scale * self.forward[previous + insertion + 1]);
                self.forward[row + u + 2] = transitions[2] * self.forward[row + deletion]
                    + transitions[8] * self.forward[row + deletion + 2];
                sum +=
                    self.forward[row + u] + self.forward[row + u + 1] + self.forward[row + u + 2];
            }
            self.scales[i] = sum;
        }

        let last_row = query_len * row_width;
        let last_scale = reciprocal(self.scales[query_len])?;
        let mut terminal = 0.0;
        for k in 1..=reference_len {
            if let Some(u) = checked_band_index(bandwidth, query_len, k)
                && u >= 3
                && u < row_width
            {
                terminal += last_scale
                    * (self.forward[last_row + u] * start_match
                        + self.forward[last_row + u + 1] * start_insert);
            }
        }
        if !terminal.is_finite() || terminal <= 0.0 {
            return Err(AlignmentError);
        }
        self.scales[query_len + 1] = terminal;

        for k in 1..=reference_len {
            if let Some(u) = checked_band_index(bandwidth, query_len, k)
                && u >= 3
                && u < row_width
            {
                self.backward[last_row + u] = start_match / self.scales[query_len] / terminal;
                self.backward[last_row + u + 1] = start_insert / self.scales[query_len] / terminal;
            }
        }

        for i in (1..query_len).rev() {
            let begin = 1.max(i.saturating_sub(bandwidth));
            let end = reference_len.min(i + bandwidth);
            let row = i * row_width;
            let next = (i + 1) * row_width;
            let scale = reciprocal(self.scales[i])?;
            for k in (begin..=end).rev() {
                let u = band_index(bandwidth, i, k);
                let diagonal = band_index(bandwidth, i + 1, k + 1);
                let insertion = band_index(bandwidth, i + 1, k);
                let deletion = band_index(bandwidth, i, k + 1);
                let weighted = if k >= reference_len {
                    0.0
                } else {
                    emission(reference[k], query[i], self.error_probabilities[i])
                        * self.backward[next + diagonal]
                };
                self.backward[row + u] = weighted * transitions[0]
                    + INSERT_EMISSION * transitions[1] * self.backward[next + insertion + 1]
                    + transitions[2] * self.backward[row + deletion + 2];
                self.backward[row + u + 1] = weighted * transitions[3]
                    + INSERT_EMISSION * transitions[4] * self.backward[next + insertion + 1];
                self.backward[row + u + 2] = if i > 1 {
                    weighted * transitions[6] + transitions[8] * self.backward[row + deletion + 2]
                } else {
                    0.0
                };
            }
            let first = band_index(bandwidth, i, begin);
            let last = band_index(bandwidth, i, end) + 2;
            for value in &mut self.backward[row + first..=row + last] {
                *value *= scale;
            }
        }

        for i in 1..=query_len {
            let begin = 1.max(i.saturating_sub(bandwidth));
            let end = reference_len.min(i + bandwidth);
            let row = i * row_width;
            let scale = reciprocal(self.scales[i])?;
            let mut total = 0.0;
            let mut maximum = 0.0;
            let mut maximum_state = -1;
            for k in begin..=end {
                let u = band_index(bandwidth, i, k);
                let matched = scale * self.forward[row + u] * self.backward[row + u];
                if matched > maximum {
                    maximum = matched;
                    maximum_state = ((k - 1) as i32) << 2;
                }
                total += matched;
                let inserted = scale * self.forward[row + u + 1] * self.backward[row + u + 1];
                if inserted > maximum {
                    maximum = inserted;
                    maximum_state = (((k - 1) as i32) << 2) | 1;
                }
                total += inserted;
            }
            if !total.is_finite() || total <= 0.0 || maximum_state < 0 {
                return Err(AlignmentError);
            }
            let posterior = maximum / total;
            let quality = (-4.343 * (1.0 - posterior).ln() + 0.499) as u32;
            self.states[i - 1] = maximum_state;
            self.posterior_qualities[i - 1] = quality.min(99) as u8;
        }

        Ok(())
    }
}

fn reciprocal(value: f64) -> Result<f64> {
    if value.is_finite() && value > 0.0 {
        Ok(value.recip())
    } else {
        Err(AlignmentError)
    }
}

fn resize_zeroed(values: &mut Vec<f64>, len: usize) {
    values.resize(len, 0.0);
    values.fill(0.0);
}

fn band_index(bandwidth: usize, query: usize, reference: usize) -> usize {
    checked_band_index(bandwidth, query, reference).unwrap()
}

fn checked_band_index(bandwidth: usize, query: usize, reference: usize) -> Option<usize> {
    let start = query.saturating_sub(bandwidth);
    reference.checked_add(1)?.checked_sub(start)?.checked_mul(3)
}

fn emission(reference: u8, query: u8, error_probability: f64) -> f64 {
    if reference > 3 || query > 3 {
        1.0
    } else if reference == query {
        1.0 - error_probability
    } else {
        error_probability * MISMATCH_EMISSION
    }
}
