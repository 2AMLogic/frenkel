//! A row of a Markdown table, as the tree's documents write it.
//!
//! [`table_cells`] is the one splitter of a row of `docs/data-provenance.md`.
//! The validation report reads the `Source` cell of a check's row through it
//! ([`crate::validation_report::standing`]), and the tests that guard the
//! table's shape and audit its M5 rows read every cell through it. A `Name`
//! cell can hold a formula with a pipe (`\|z\|`); a split at every `|` moves
//! the columns after it, so the report and the tests share this splitter and
//! cannot disagree about where a cell ends.

/// Split a table line into trimmed cells. Pipes inside backticks or escaped
/// as `\|` do not split.
#[must_use]
pub fn table_cells(line: &str) -> Vec<String> {
    let line = line.trim();
    let inner = line.strip_prefix('|').unwrap_or(line);
    let inner = inner.strip_suffix('|').unwrap_or(inner);
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_code = false;
    let mut chars = inner.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\\' if chars.peek() == Some(&'|') => {
                cur.push('|');
                chars.next();
            }
            '`' => {
                in_code = !in_code;
                cur.push(c);
            }
            '|' if !in_code => out.push(std::mem::take(&mut cur).trim().to_string()),
            _ => cur.push(c),
        }
    }
    out.push(cur.trim().to_string());
    out
}

#[cfg(test)]
mod tests {
    use super::table_cells;

    #[test]
    fn cells_are_trimmed_and_the_outer_pipes_dropped() {
        assert_eq!(table_cells("| a | b c |"), ["a", "b c"]);
        assert_eq!(table_cells("  a | b  "), ["a", "b"]);
        assert_eq!(table_cells("|---|---|"), ["---", "---"]);
    }

    #[test]
    fn an_escaped_pipe_stays_in_its_cell() {
        assert_eq!(
            table_cells(r"| `\|z\|` < 4 | 1 | f |"),
            ["`|z|` < 4", "1", "f"]
        );
        assert_eq!(table_cells(r"| a \| b | doi:1 |"), ["a | b", "doi:1"]);
    }

    #[test]
    fn a_pipe_inside_backticks_stays_in_its_cell() {
        assert_eq!(table_cells("| `a|b` | doi:1 |"), ["`a|b`", "doi:1"]);
        assert_eq!(table_cells("| `a|b` |c| d |"), ["`a|b`", "c", "d"]);
    }
}
