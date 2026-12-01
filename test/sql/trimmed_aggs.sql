CREATE TABLE random_data (v double precision, i int);
INSERT INTO random_data SELECT prng(10000, 45547, 34471541, 3, 1000000), generate_series(1,10000);

-- trimmed aggregates
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.0, 1.0)   BETWEEN 4750000 AND 5250000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.0, 0.5)   BETWEEN 1200000 AND 1300000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.5, 1.0)   BETWEEN 3700000 AND 3800000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.25, 0.75) BETWEEN 2450000 AND 2550000 FROM random_data;

SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.0, 1.0)   BETWEEN 490 AND 510 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.0, 0.5)   BETWEEN 240 AND 260 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.5, 1.0)   BETWEEN 740 AND 760 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.25, 0.75) BETWEEN 490 AND 510 FROM random_data;

-- trimmed aggregates, <value, count> API
SELECT ddsketch_sum(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.0, 1.0)   BETWEEN 3 * 4750000 AND 3 * 5250000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.0, 0.5)   BETWEEN 3 * 1200000 AND 3 * 1300000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.5, 1.0)   BETWEEN 3 * 3700000 AND 3 * 3800000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.25, 0.75) BETWEEN 3 * 2450000 AND 3 * 2550000 FROM random_data;

SELECT ddsketch_avg(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.0, 1.0)   BETWEEN 490 AND 510 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.0, 0.5)   BETWEEN 240 AND 260 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.5, 1.0)   BETWEEN 740 AND 760 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 1 + mod(i,5), 0.05, 1024), 0.25, 0.75) BETWEEN 490 AND 510 FROM random_data;

-- trimmed aggregates when aggregating sketches
WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_sum(ddsketch(s), 0.0, 1.0)   BETWEEN 4750000 AND 5250000 FROM sketches;

WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_sum(ddsketch(s), 0.0, 0.5)   BETWEEN 1200000 AND 1300000 FROM sketches;

WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_sum(ddsketch(s), 0.5, 1.0)   BETWEEN 3700000 AND 3800000 FROM sketches;

WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_sum(ddsketch(s), 0.25, 0.75) BETWEEN 2450000 AND 2550000 FROM sketches;

WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_avg(ddsketch(s), 0.0, 1.0)   BETWEEN 490 AND 510 FROM sketches;

WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_avg(ddsketch(s), 0.0, 0.5)   BETWEEN 240 AND 260 FROM sketches;

WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_avg(ddsketch(s), 0.5, 1.0)   BETWEEN 740 AND 760 FROM sketches;

WITH sketches AS (SELECT mod(i,5) AS c, ddsketch(1000 * v, 0.05, 1024) AS s FROM random_data GROUP BY 1)
SELECT ddsketch_avg(ddsketch(s), 0.25, 0.75) BETWEEN 490 AND 510 FROM sketches;

-- trimmed aggregates for a single sketch
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.0, 1.0)   BETWEEN 4750000 AND 5250000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.0, 0.5)   BETWEEN 1200000 AND 1300000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.5, 1.0)   BETWEEN 3700000 AND 3800000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.25, 0.75) BETWEEN 2450000 AND 2550000 FROM random_data;

SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.0, 1.0)   BETWEEN 490 AND 510 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.0, 0.5)   BETWEEN 240 AND 260 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.5, 1.0)   BETWEEN 740 AND 760 FROM random_data;
SELECT ddsketch_avg(ddsketch(1000 * v, 0.05, 1024), 0.25, 0.75) BETWEEN 490 AND 510 FROM random_data;

-- check trim parameters
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), -0.1, 1.0)   BETWEEN 4750000 AND 5250000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.1, 1.1)   BETWEEN 4750000 AND 5250000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.9, 0.1)   BETWEEN 4750000 AND 5250000 FROM random_data;
SELECT ddsketch_sum(ddsketch(1000 * v, 0.05, 1024), 0.5, 0.5) IS NULL FROM random_data;

-- Negative buckets must contribute negative sums and averages.
WITH sketch AS (
    SELECT ddsketch(v, 0.05, 16) AS s FROM (VALUES (-2.0), (-1.0)) t(v)
)
SELECT ddsketch_sum(s) BETWEEN -3.15 AND -2.85 AS negative_sum,
       ddsketch_avg(s) BETWEEN -1.575 AND -1.425 AS negative_avg
FROM sketch;

WITH sketch AS (
    SELECT ddsketch(v, 0.05, 16) AS s
    FROM (VALUES (-2.0), (-1.0), (1.0), (2.0)) t(v)
)
SELECT abs(ddsketch_sum(s)) < 1e-12 AS symmetric_sum,
       ddsketch_sum(s, 0.0, 0.5) BETWEEN -3.15 AND -2.85 AS negative_half
FROM sketch;

-- An all-zero sketch has non-NULL zero sum and average.
SELECT ddsketch_sum(ddsketch(0.0, 3::bigint, 0.05, 16)) AS zero_sum,
       ddsketch_avg(ddsketch(0.0, 3::bigint, 0.05, 16)) AS zero_avg;

-- Zeros count toward both the average divisor and trimmed rank positions.
WITH sketch AS (
    SELECT ddsketch(v, 0.05, 16) AS s FROM (VALUES (0.0), (0.0), (0.0), (2.0)) t(v)
)
SELECT ddsketch_sum(s) / ddsketch_avg(s) = ddsketch_count(s) AS counts_zeros,
       ddsketch_sum(s, 0.0, 0.5) AS zero_prefix_sum,
       ddsketch_avg(s, 0.0, 0.5) AS zero_prefix_avg
FROM sketch;

-- overflows close to INT64_MAX - The results should be about the same as for a
-- sketch with much lower counts, but we can't expect the results to match exactly
-- due to rounding errors, so we use check_relative_erro.

-- two positive buckets, counts adding up to INT64_MAX-1
SELECT check_relative_error(
    (SELECT ddsketch_avg(ddsketch(v, n, 0.05, 16), 0.0, 1.0)
       FROM (VALUES (1.0::double precision, 4611686018427387903::bigint),
             (2.0::double precision, 4611686018427387903::bigint)) t(v, n)),
    (SELECT ddsketch_avg(ddsketch(v, n, 0.05, 16), 0.0, 1.0)
       FROM (VALUES (1.0::double precision, 1::bigint),
             (2.0::double precision, 1::bigint)) t(v, n)),
    1e-9) AS avg_matches;

-- negative, zero and positive buckets, counts adding up to INT64_MAX-1
SELECT check_relative_error(
    (SELECT ddsketch_avg(ddsketch(v, n, 0.05, 16), 0.0, 1.0)
       FROM (VALUES (-2.0::double precision, 3074457345618258602::bigint),
             ( 0.0::double precision, 3074457345618258602::bigint),
             ( 1.0::double precision, 3074457345618258602::bigint)) t(v, n)),
    (SELECT ddsketch_avg(ddsketch(v, n, 0.05, 16), 0.0, 1.0)
       FROM (VALUES (-2.0::double precision, 1::bigint),
             ( 0.0::double precision, 1::bigint),
             ( 1.0::double precision, 1::bigint)) t(v, n)),
    1e-9) AS avg_matches;

-- a single bucket with exactly INT64_MAX items
SELECT check_relative_error(
    (SELECT ddsketch_avg(ddsketch(1.0, 9223372036854775807::bigint, 0.05, 16), 0.0, 1.0)),
    (SELECT ddsketch_avg(ddsketch(1.0, 1::bigint, 0.05, 16), 0.0, 1.0)),
    1e-9) AS avg_matches;

-- partially trimmed ranges have to be well behaved too - with the same number
-- of items in each of the three buckets, trimming the bottom and the top third
-- has to leave just the middle (zero) bucket
CREATE TEMP TABLE trimmed_overflow_sketch AS
SELECT ddsketch(v, n, 0.05, 16) AS s
  FROM (VALUES (-2.0::double precision, 3074457345618258602::bigint),
        ( 0.0::double precision, 3074457345618258602::bigint),
        ( 1.0::double precision, 3074457345618258602::bigint)) t(v, n);

SELECT ddsketch_count(s) AS total_count FROM trimmed_overflow_sketch;

-- With the counts this high, the 1/3 and 2/3 will not align perfectly with
-- the buckets, but will be rounded to get a couple items from the first and
-- third bucket, so don't expect exact result.
--
-- Note: The 1e3 tolerance is needed, because double arithmetics has ULP > 1.0,
-- and in this case (3074457345618258602 * 3) / 3.0 = 3074457345618258432.
SELECT abs(ddsketch_sum(s, 1.0/3.0, 2.0/3.0)) < 1e3 AS middle_is_zero,
       abs(ddsketch_avg(s, 1.0/3.0, 2.0/3.0)) < 1e-9 AS middle_avg_is_zero
  FROM trimmed_overflow_sketch;

-- the whole range must not be empty, and the bottom/top parts must have the
-- expected signs
SELECT ddsketch_sum(s, 0.0, 1.0) < 0 AS total_negative,
       ddsketch_sum(s, 0.0, 1.0/3.0) < 0 AS bottom_negative,
       ddsketch_sum(s, 2.0/3.0, 1.0) > 0 AS top_positive
  FROM trimmed_overflow_sketch;

-- empty ranges are still empty
SELECT ddsketch_sum(s, 0.0, 0.0) AS empty_low,
       ddsketch_avg(s, 1.0, 1.0) AS empty_high
  FROM trimmed_overflow_sketch;

DROP TABLE trimmed_overflow_sketch;

-- equal bounds describe an empty interval, including nonintegral ranks.
WITH sketches AS (
    SELECT v, n, ddsketch(v, n, 0.05, 16) AS s
    FROM (VALUES (-1.0::float8), (0.0), (1.0)) vals(v)
    CROSS JOIN (VALUES (1::bigint), (3), (5)) counts(n)
    GROUP BY v, n
)
SELECT v, n, p,
       (ddsketch_sum(s, p, p) IS NULL) AS empty_sums,
       (ddsketch_avg(s, p, p) IS NULL) AS empty_averages
FROM sketches
CROSS JOIN (VALUES (0.0::float8), (0.25), (0.5), (0.75), (1.0)) bounds(p)
ORDER BY v, n, p;

-- a nonempty interval inside one rank must continue to include that rank.
SELECT ddsketch_sum(ddsketch(1.0, 3::bigint, 0.05, 16), 0.4, 0.41) BETWEEN 0.95 AND 1.05 AS nonempty_sum,
       ddsketch_avg(ddsketch(1.0, 3::bigint, 0.05, 16), 0.4, 0.41) BETWEEN 0.95 AND 1.05 AS nonempty_average;

-- An outlier that is trimmed away must not affect the result in any way, no
-- matter how extreme it is. Calculating the middle of the bucket with the
-- extreme value overflows, which must not matter for a bucket that is
-- outside the range.
WITH sketches AS (
    SELECT ddsketch(a, 0.05, 16) AS extreme, ddsketch(b, 0.05, 16) AS moderate
      FROM (VALUES (-1e308, -10.0), (1.0, 1.0), (2.0, 2.0), (3.0, 3.0)) t(a, b)
)
SELECT ddsketch_sum(extreme, 0.25, 0.75) = ddsketch_sum(moderate, 0.25, 0.75) AS sum_matches,
       ddsketch_avg(extreme, 0.25, 0.75) = ddsketch_avg(moderate, 0.25, 0.75) AS avg_matches
  FROM sketches;

-- Values (and counts) high enough to overflow the intermediate calculations
-- must not break the results, as long as the results fit into a double.

-- a single value in the top half of the double range (the boundaries of the
-- bucket can't be simply added when calculating the middle)
SELECT ddsketch_sum(s) BETWEEN 9.5e307 AND 1.06e308 AS sum_matches,
       ddsketch_avg(s) BETWEEN 9.5e307 AND 1.06e308 AS avg_matches,
       ddsketch_sum(s) = -ddsketch_sum(n) AS negative_sum_matches,
       ddsketch_avg(s) = -ddsketch_avg(n) AS negative_avg_matches
  FROM (SELECT ddsketch(1e308, 0.05, 16) AS s, ddsketch(-1e308, 0.05, 16) AS n) q;

-- a small part of a bucket with a lot of large values (the range of the
-- bucket can't be simply multiplied by the number of values)
SELECT ddsketch_sum(s, 0.999999, 1.0) BETWEEN 9.0e305 AND 1.11e306 AS sum_matches,
       ddsketch_avg(s, 0.999999, 1.0) BETWEEN 9.0e299 AND 1.11e300 AS avg_matches
  FROM (SELECT ddsketch(1e300, 1000000000000::bigint, 0.05, 16) AS s) q;

-- The average always fits into a double, even if the sum does not.
SELECT ddsketch_avg(ddsketch(1e304, 100000::bigint, 0.05, 16)) BETWEEN 9.5e303 AND 1.06e304 AS avg_matches;

-- Large values of both signs cancel out, both in the average and in the sum
-- (although adding just the negative ones overflows).
SELECT ddsketch_avg(ddsketch(v, 100000::bigint, 0.05, 16)) AS symmetric_avg,
       ddsketch_sum(ddsketch(v, 100000::bigint, 0.05, 16)) AS symmetric_sum
  FROM (VALUES (-1e304), (1e304)) t(v);

SELECT ddsketch_sum(ddsketch(v, c, 0.05, 16)) BETWEEN 9.5e303 AND 1.06e304 AS sum_matches
  FROM (VALUES (-1e304, 100000::bigint), (1e304, 100001::bigint)) t(v, c);

-- A sum that does not fit into a double is an error, as for the built-in
-- aggregates.
SELECT ddsketch_sum(ddsketch(1e304, 100000::bigint, 0.05, 16));
SELECT ddsketch_sum(ddsketch(-1e304, 100000::bigint, 0.05, 16));

-- The same with counts low enough for the number of values to matter, when
-- calculating the sum from the average.
SELECT ddsketch_sum(ddsketch(v, c, 0.05, 16)) BETWEEN 9.5e307 AND 1.06e308 AS sum_matches
  FROM (VALUES (-1e308, 2::bigint), (1e308, 3::bigint)) t(v, c);

-- A range starting or ending in the middle of a bucket includes just the
-- matching part of the bucket (assuming the values in the bucket are
-- distributed uniformly), so the result is the middle of that part.
WITH sketch AS (SELECT ddsketch(1.0, 100::bigint, 0.05, 16) AS s),
     bucket AS (SELECT bucket_lower AS l, bucket_upper - bucket_lower AS w FROM sketch, ddsketch_buckets(s))
SELECT abs(ddsketch_avg(s, 0.0, 0.5) - (l + 0.25 * w)) < 1e-12 AS bottom_half,
       abs(ddsketch_avg(s, 0.5, 1.0) - (l + 0.75 * w)) < 1e-12 AS top_half,
       abs(ddsketch_avg(s, 0.25, 0.75) - (l + 0.5 * w)) < 1e-12 AS middle,
       abs(ddsketch_sum(s, 0.0, 0.5) - 50 * (l + 0.25 * w)) < 1e-10 AS bottom_half_sum,
       abs(ddsketch_sum(s, 0.5, 1.0) - 50 * (l + 0.75 * w)) < 1e-10 AS top_half_sum
  FROM sketch, bucket;
