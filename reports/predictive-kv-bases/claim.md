# Choosing a basis for compressed attention

A predictor uses the initial tokens to center keys before rotation. A small codebook then selects a basis per block. On 32 WikiText-2 test blocks with Qwen2.5-0.5B, excess perplexity above full precision fell 34.47% against an anchor-centered rival. Including metadata and protected tokens brings the cost to 2.60547 bits per scalar.

The check uses 512-token contexts and simulated quantization. A block with unusual text exposed tail sensitivity. Neither throughput nor memory use of a fused implementation was measured. The method combines known ingredients.

The [manuscript](paper.tex) defines the methods, inputs, metrics, comparators and exclusions. See the [review summary](outside_check.md) for qualifications. The score file contains per-block mean negative log likelihood from the independent replay, grouped by panel and method. Perplexity is the exponential of the average.
