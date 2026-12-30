# Which cached tokens should survive?

GeoProd ranks tokens by angular distance from a key anchor times distance from the value mean. At a logical limit of 204 active slots per head on Qwen2.5-0.5B it retained 35 of 64 passkey prefixes. A raw-norm product came close and an attention-based score had lower perplexity but no prefix hits.

Centering remains inconclusive. Stricter answer matching cut independent prefix hits from 23 to 19 of 32. The original code kept two keys. A one-key check at matched batch size does not establish fused-kernel speed or physical memory savings.

The [manuscript](paper.tex) defines the methods, inputs, metrics, comparators and exclusions. See the [review summary](outside_check.md) for qualifications. The score file contains block mean negative log likelihood and Boolean prefix matches for each method. Perplexity is the exponential of the mean loss.
