use std::iter::FusedIterator;
use std::ops::{Bound, Index, RangeBounds};

use anyhow::bail;
use bitvec::{
    field::BitField, order::Lsb0, slice::BitSlice, slice::ChunksExact,
    vec::BitVec,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum SmallValue {
    Unset = 0b00,
    Two = 0b01,
    Three = 0b10,
    Four = 0b11,
}

impl SmallValue {
    fn decode(encoded: u8) -> Self {
        match encoded {
            0b00 => Self::Unset,
            0b01 => Self::Two,
            0b10 => Self::Three,
            0b11 => Self::Four,
            _ => unreachable!("a two-bit field cannot exceed 3"),
        }
    }

    /// Converts a set value into its numeric representation.
    pub fn value(self) -> Option<u8> {
        match self {
            Self::Unset => None,
            Self::Two => Some(2),
            Self::Three => Some(3),
            Self::Four => Some(4),
        }
    }

    pub fn is_set(self) -> bool {
        self != Self::Unset
    }
}

impl TryFrom<u8> for SmallValue {
    type Error = anyhow::Error;

    fn try_from(value: u8) -> Result<Self, Self::Error> {
        match value {
            2 => Ok(Self::Two),
            3 => Ok(Self::Three),
            4 => Ok(Self::Four),
            _ => bail!("value must be 2, 3, or 4"),
        }
    }
}

#[derive(Debug, Clone)]
pub struct SmallCounts {
    bits: BitVec<u8, Lsb0>,
}

impl SmallCounts {
    const BITS_PER_VALUE: usize = 2;

    /// Creates `len` entries, all initialized to `Unset`.
    pub fn with_len(len: usize) -> Self {
        let bit_len = len
            .checked_mul(Self::BITS_PER_VALUE)
            .expect("SmallNumbers length overflow");

        Self {
            // All zero bits means every entry is Unset.
            bits: BitVec::repeat(false, bit_len),
        }
    }

    pub fn len(&self) -> usize {
        self.bits.len() / Self::BITS_PER_VALUE
    }

    pub fn is_empty(&self) -> bool {
        self.bits.is_empty()
    }

    /// Returns `None` when `index` is out of bounds.
    ///
    /// An in-bounds unset entry is returned as
    /// `Some(SmallValue::Unset)`.
    pub fn get(&self, index: usize) -> Option<SmallValue> {
        if index >= self.len() {
            return None;
        }

        let start = index * Self::BITS_PER_VALUE;
        let encoded =
            self.bits[start..start + Self::BITS_PER_VALUE].load_le::<u8>();

        Some(SmallValue::decode(encoded))
    }

    pub fn set(&mut self, index: usize, value: SmallValue) {
        assert!(
            index < self.len(),
            "index {index} out of bounds for length {}",
            self.len()
        );

        let start = index * Self::BITS_PER_VALUE;

        self.bits[start..start + Self::BITS_PER_VALUE]
            .store_le::<u8>(value as u8);
    }

    /// Convenience method accepting the numeric values 2, 3, or 4.
    pub fn set_number(
        &mut self,
        index: usize,
        value: u8,
    ) -> anyhow::Result<()> {
        self.set(index, SmallValue::try_from(value)?);
        Ok(())
    }

    pub fn unset(&mut self, index: usize) {
        self.set(index, SmallValue::Unset);
    }

    pub fn iter(&self) -> SmallNumbersIter<'_> {
        SmallNumbersIter {
            chunks: self.bits.chunks_exact(Self::BITS_PER_VALUE),
        }
    }

    pub fn reset(&mut self, length: usize) {
        self.bits.iter_mut().for_each(|mut x| *x = false);
        let bit_len = length
            .checked_mul(Self::BITS_PER_VALUE)
            .expect("SmallNumbers length overflow");
        self.bits.resize(bit_len, false);
    }
}

pub struct SmallNumbersIter<'a> {
    chunks: ChunksExact<'a, u8, Lsb0>,
}

impl Iterator for SmallNumbersIter<'_> {
    type Item = SmallValue;

    fn next(&mut self) -> Option<Self::Item> {
        self.chunks
            .next()
            .map(|chunk| SmallValue::decode(chunk.load_le::<u8>()))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.chunks.size_hint()
    }
}

impl DoubleEndedIterator for SmallNumbersIter<'_> {
    fn next_back(&mut self) -> Option<Self::Item> {
        self.chunks
            .next_back()
            .map(|chunk| SmallValue::decode(chunk.load_le::<u8>()))
    }
}

impl ExactSizeIterator for SmallNumbersIter<'_> {
    fn len(&self) -> usize {
        self.chunks.len()
    }
}

impl FusedIterator for SmallNumbersIter<'_> {}

impl<'a> IntoIterator for &'a SmallCounts {
    type Item = SmallValue;
    type IntoIter = SmallNumbersIter<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl Index<usize> for SmallCounts {
    type Output = SmallValue;

    fn index(&self, index: usize) -> &Self::Output {
        const DECODE: [SmallValue; 4] = [
            SmallValue::Unset,
            SmallValue::Two,
            SmallValue::Three,
            SmallValue::Four,
        ];

        let start = index
            .checked_mul(Self::BITS_PER_VALUE)
            .expect("SmallNumbers index overflow");

        let field = self
            .bits
            .get(start..start + Self::BITS_PER_VALUE)
            .unwrap_or_else(|| {
                panic!(
                    "index {index} out of bounds for SmallNumbers of length {}",
                    self.len()
                )
            });

        let encoded = field.load_le::<u8>() as usize;
        &DECODE[encoded]
    }
}

impl SmallCounts {
    pub fn slice<R>(&self, range: R) -> SmallNumbersSlice<'_>
    where
        R: RangeBounds<usize>,
    {
        let len = self.len();

        let start = match range.start_bound() {
            Bound::Included(&index) => index,

            Bound::Excluded(&index) => {
                index.checked_add(1).expect("slice start overflow")
            }

            Bound::Unbounded => 0,
        };

        let end = match range.end_bound() {
            Bound::Included(&index) => {
                index.checked_add(1).expect("slice end overflow")
            }

            Bound::Excluded(&index) => index,

            Bound::Unbounded => len,
        };

        assert!(start <= end, "slice start {start} exceeds slice end {end}");

        assert!(
            end <= len,
            "range end {end} out of bounds for SmallNumbers of length {len}"
        );

        let bit_start = start
            .checked_mul(Self::BITS_PER_VALUE)
            .expect("bit index overflow");

        let bit_end =
            end.checked_mul(Self::BITS_PER_VALUE).expect("bit index overflow");

        SmallNumbersSlice { bits: &self.bits[bit_start..bit_end] }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct SmallNumbersSlice<'a> {
    bits: &'a BitSlice<u8, Lsb0>,
}

impl<'a> SmallNumbersSlice<'a> {
    const BITS_PER_VALUE: usize = 2;

    pub fn len(&self) -> usize {
        self.bits.len() / Self::BITS_PER_VALUE
    }

    pub fn is_empty(&self) -> bool {
        self.bits.is_empty()
    }

    pub fn get(&self, index: usize) -> Option<SmallValue> {
        let start = index.checked_mul(Self::BITS_PER_VALUE)?;
        let end = start.checked_add(Self::BITS_PER_VALUE)?;
        let field = self.bits.get(start..end)?;

        Some(SmallValue::decode(field.load_le::<u8>()))
    }

    pub fn iter(&self) -> SmallNumbersIter<'_> {
        SmallNumbersIter {
            chunks: self.bits.chunks_exact(Self::BITS_PER_VALUE),
        }
    }
}

#[cfg(test)]
mod small_counts_tests {
    use crate::pileup::small_counts::{SmallCounts, SmallValue};

    #[test]
    fn basic_small_counts_tests() {
        let mut values = SmallCounts::with_len(6);
        assert_eq!(values.len(), 6);

        let v = values[1];
        assert_eq!(v, SmallValue::Unset);

        values.set(1, SmallValue::Four);
        values.set(2, SmallValue::Two);

        assert_eq!(values[1], SmallValue::Four);
        assert_eq!(values[2], SmallValue::Two);
        assert_eq!(values[0], SmallValue::Unset);
        let sl = values.slice(2..6);
        assert_eq!(sl.len(), 4);
        assert_eq!(sl.get(0).unwrap(), SmallValue::Two);
    }
}
