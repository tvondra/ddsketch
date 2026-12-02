-- test parsing the text representation of sketches (ddsketch_in)
--
-- The input function has to reject malformed values - missing or unexpected
-- parts, fields that fail to parse or are out of range for their data type,
-- a list of buckets that does not match the header, and bucket counts that
-- would overflow. And it has to accept valid values, including values at the
-- boundaries of the allowed ranges.
--

-- don't print the (long) input values for each error
\set VERBOSITY terse

-- a valid sketch (with negative, zero and positive values)
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;

-- missing or misspelled keywords
SELECT ''::ddsketch;
SELECT 'flag 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 cnt 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 max_buckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 bucket 2 1 (0, 1) (7, 1)'::ddsketch;

-- missing and unexpected spaces
SELECT ' flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0  count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1(0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1)(7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1)  (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0 , 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1 ) (7, 1)'::ddsketch;

-- malformed buckets
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 [0, 1] (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0; 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1] (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1'::ddsketch;

-- truncated values
SELECT 'flags 0 count 3'::ddsketch;
SELECT 'flags 0 count 3 alpha'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7,'::ddsketch;

-- trailing characters
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1) '::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)x'::ddsketch;

-- fields that fail to parse
SELECT 'flags x count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count x alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha x zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count x maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets x buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets x 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 x (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (x, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, x) (7, 1)'::ddsketch;

-- fields out of range for their data type
SELECT 'flags 2147483648 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 9223372036854775808 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count -9223372036854775809 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 1e999 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 1e-999 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 9223372036854775808 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 2147483648 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2147483648 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 -2147483649 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (2147483648, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 9223372036854775808) (7, 1)'::ddsketch;

-- negative flags and total count
SELECT 'flags -1 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count -1 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;

-- bucket indexes just outside the indexable range for the alpha
SELECT 'flags 0 count 2 alpha 0.1 zero_count 0 maxbuckets 1024 buckets 2 0 (-3530, 1) (3537, 1)'::ddsketch;
SELECT 'flags 0 count 2 alpha 0.1 zero_count 0 maxbuckets 1024 buckets 2 0 (-3529, 1) (3538, 1)'::ddsketch;

-- a subnormal alpha (positive or negative) is parsed fine, but it's out of
-- the allowed range
SELECT 'flags 0 count 3 alpha 1e-310 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha -1e-310 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;

-- fewer or more buckets than declared in the header
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 3 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 1 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 2 maxbuckets 1024 buckets 0 0 (7, 1)'::ddsketch;

-- the number of negative buckets determines which buckets are negative, and
-- the indexes have to be descending in the negative part and ascending in
-- the positive part
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 0 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 2 (7, 1) (0, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 0 (7, 1) (0, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 2 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 0 (0, 1) (0, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 2 (0, 1) (0, 1)'::ddsketch;

-- total count has to match the zero bucket and the buckets
SELECT 'flags 0 count 2 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 4 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, -1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 2 maxbuckets 1024 buckets 0 0'::ddsketch;

-- the sum of bucket counts (and the zero bucket) must not overflow, even if
-- it'd wrap around to match the total count
SELECT 'flags 0 count 9223372036854775807 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 1 0 (0, 9223372036854775807)'::ddsketch;
SELECT 'flags 0 count 9223372036854775807 alpha 0.050000 zero_count 0 maxbuckets 1024 buckets 2 1 (0, 9223372036854775807) (7, 1)'::ddsketch;
SELECT 'flags 0 count 1 alpha 0.050000 zero_count 0 maxbuckets 1024 buckets 3 0 (0, 9223372036854775807) (7, 9223372036854775807) (14, 3)'::ddsketch;

-- valid values at the boundaries of the allowed ranges
SELECT 'flags 0 count 3 alpha 0.0001 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.1 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 32768 buckets 2 1 (0, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 16 alpha 0.050000 zero_count 0 maxbuckets 16 buckets 16 8 (7, 1) (6, 1) (5, 1) (4, 1) (3, 1) (2, 1) (1, 1) (0, 1) (0, 1) (1, 1) (2, 1) (3, 1) (4, 1) (5, 1) (6, 1) (7, 1)'::ddsketch;
SELECT 'flags 0 count 3 alpha 0.050000 zero_count 3 maxbuckets 1024 buckets 0 0'::ddsketch;
SELECT 'flags 0 count 2 alpha 0.1 zero_count 0 maxbuckets 1024 buckets 2 0 (-3529, 1) (3537, 1)'::ddsketch;
SELECT 'flags 0 count 2 alpha 0.1 zero_count 0 maxbuckets 1024 buckets 2 2 (3537, 1) (-3529, 1)'::ddsketch;
SELECT 'flags 0 count 9223372036854775807 alpha 0.050000 zero_count 0 maxbuckets 1024 buckets 1 0 (0, 9223372036854775807)'::ddsketch;
SELECT 'flags 0 count 9223372036854775807 alpha 0.050000 zero_count 9223372036854775806 maxbuckets 1024 buckets 1 1 (0, 1)'::ddsketch;
SELECT 'flags 0 count 9223372036854775807 alpha 0.050000 zero_count 0 maxbuckets 1024 buckets 2 1 (0, 9223372036854775806) (7, 1)'::ddsketch;

-- soft errors
--
-- Since PostgreSQL 16 the caller of an input function may ask for the error
-- to be saved instead of thrown. That's how pg_input_is_valid() tests a value
-- without failing, and how COPY skips malformed rows with ON_ERROR ignore -
-- so the input function must not throw any of the errors above on its own.
--
-- Run one value for each error check (and a valid one) through
-- pg_input_is_valid() and pg_input_error_info(). None of them may raise an
-- error, and the saved message has to be the one an ordinary cast throws.
CREATE TABLE parse_checks_inputs (id int, v text);

INSERT INTO parse_checks_inputs VALUES
    ( 1, 'flags 0count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    ( 2, ' flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    ( 3, 'flags 0 count 3 alpha 0.050000 zero 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    ( 4, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets x buckets 2 1 (0, 1) (7, 1)'),
    ( 5, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 9223372036854775808) (7, 1)'),
    ( 6, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 2147483648 (0, 1) (7, 1)'),
    ( 7, 'flags 0 count 3 alpha x zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    ( 8, 'flags 0 count 3 alpha 1e999 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    ( 9, 'flags 1 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    (10, 'flags 0 count 3 alpha 0.5 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    (11, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 8 buckets 2 1 (0, 1) (7, 1)'),
    (12, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets -1 1 (0, 1) (7, 1)'),
    (13, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 -1 (0, 1) (7, 1)'),
    (14, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 3 (0, 1) (7, 1)'),
    (15, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 16 buckets 17 1 (0, 1) (7, 1)'),
    (16, 'flags 0 count 0 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    (17, 'flags 0 count 3 alpha 0.050000 zero_count -1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    (18, 'flags 0 count 3 alpha 0.050000 zero_count 4 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    (19, 'flags 0 count 2 alpha 0.1 zero_count 0 maxbuckets 1024 buckets 2 0 (-3529, 1) (3538, 1)'),
    (20, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 2 (0, 1) (7, 1)'),
    (21, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 0 (7, 1) (0, 1)'),
    (22, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 0) (7, 1)'),
    (23, 'flags 0 count 9223372036854775807 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 1 0 (0, 9223372036854775807)'),
    (24, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 1 1 (0, 1) (7, 1)'),
    (25, 'flags 0 count 4 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)'),
    (26, 'flags 0 count 3 alpha 0.050000 zero_count 1 maxbuckets 1024 buckets 2 1 (0, 1) (7, 1)');

-- the message of the error an ordinary cast throws (NULL if there is none)
CREATE FUNCTION parse_checks_error(p_value text) RETURNS text
LANGUAGE plpgsql AS $$
DECLARE
    s ddsketch;
BEGIN
    s := p_value::ddsketch;
    RETURN NULL;
EXCEPTION WHEN OTHERS THEN
    RETURN SQLERRM;
END;
$$;

-- Older releases have no soft errors (and no pg_input_is_valid), so there
-- is nothing to test. Fall back to the thrown error there, to get the same
-- output on all releases.
SELECT current_setting('server_version_num')::int >= 160000 AS has_soft_errors \gset

\if :has_soft_errors
CREATE FUNCTION parse_checks_soft(p_value text, OUT valid boolean, OUT message text)
LANGUAGE sql AS $$
    SELECT pg_input_is_valid(p_value, 'ddsketch'),
           (pg_input_error_info(p_value, 'ddsketch')).message;
$$;
\else
CREATE FUNCTION parse_checks_soft(p_value text, OUT valid boolean, OUT message text)
LANGUAGE sql AS $$
    SELECT parse_checks_error(p_value) IS NULL, parse_checks_error(p_value);
$$;
\endif

SELECT i.id, s.valid,
       s.message IS NOT DISTINCT FROM parse_checks_error(i.v) AS same_as_cast,
       s.message
  FROM parse_checks_inputs i, LATERAL parse_checks_soft(i.v) s
 ORDER BY i.id;

DROP FUNCTION parse_checks_soft(text);
DROP FUNCTION parse_checks_error(text);
DROP TABLE parse_checks_inputs;
