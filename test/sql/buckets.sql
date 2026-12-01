-- A target-list SRF and LIMIT also keep the unfixed NaN cases bounded.
SELECT ddsketch_buckets(0.05, 'NaN'::float8, 1.0) LIMIT 1;
SELECT ddsketch_buckets(0.05, -1.0, 'NaN'::float8) LIMIT 1;
SELECT ddsketch_buckets(0.05, '-Infinity'::float8, 1.0) LIMIT 1;
SELECT ddsketch_buckets(0.05, -1.0, 'Infinity'::float8) LIMIT 1;

-- Name the failing endpoint and report its absolute magnitude.
SELECT ddsketch_buckets(0.1, -1.7e308::float8, 1.0) LIMIT 1;
SELECT ddsketch_buckets(0.1, -1.0, 1.7e308::float8) LIMIT 1;

-- buckets close to min indexable values
SELECT * FROM ddsketch_buckets(0.05, -2e-320, -1e-320);
SELECT * FROM ddsketch_buckets(0.05, 1e-320, 2e-320);

SELECT * FROM ddsketch_buckets(0.05, -1e-307, 1e-320);
SELECT * FROM ddsketch_buckets(0.05, -1e-320, 1e-307);

SELECT * FROM ddsketch_buckets(0.05, -1e-307, 1e-307);

-- exact zero, should produce just one bucket
SELECT * FROM ddsketch_buckets(0.05, -2.4592921594026965e-308, 2.46e-308);
SELECT * FROM ddsketch_buckets(0.05, -2.46e-308, 2.4592921594026965e-308);

-- a range with a single value is the bucket for that value, and the largest
-- indexable values are valid endpoints
SELECT count(*) FROM ddsketch_buckets(0.05, 1.0, 1.0);
SELECT count(*) FROM ddsketch_buckets(0.05, -1.0, -1.0);
SELECT count(*) FROM ddsketch_info(0.05) i, ddsketch_buckets(0.05, i.max_indexable, i.max_indexable);
SELECT count(*) FROM ddsketch_info(0.05) i, ddsketch_buckets(0.05, -i.max_indexable, -i.max_indexable);
