/* Generate examples/mixed-quartet.tsv with Curupixá 03ef66d. */
#include <curupixa/phylogenetics.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void check(crpx_status status)
{
    if (status != CRPX_OK) {
        fprintf(stderr, "Curupixa status %d\n", (int)status);
        exit(EXIT_FAILURE);
    }
}

static crpx_node_id leaf(const crpx_tree *tree, const char *name)
{
    for (size_t j = 0; j < crpx_tree_node_count(tree); ++j) {
        const char *label = crpx_tree_label(tree, (crpx_node_id)j);
        if (label && strcmp(label, name) == 0) return (crpx_node_id)j;
    }
    exit(EXIT_FAILURE);
}

static void gaussian(crpx_tree *tree, crpx_node_id *tips, int lambda)
{
    double x[] = {1,1,1,1,1,1,1,1}, y[] = {1,3,3,5,7,9,9,11};
    crpx_regression_data d = {8, 1, x, y, NULL, NULL, NULL};
    crpx_trait_covariance_options trait;
    crpx_trait_covariance_options_init(&trait);
    trait.lambda = lambda;
    crpx_mixed_plan *plan = NULL;
    check(crpx_phylogenetic_mixed_plan_new(tree, tips, 8, &trait, NULL, 0, NULL, &plan));
    crpx_mixed_options opts;
    crpx_mixed_options_init(&opts, CRPX_GLM_GAUSSIAN);
    for (int restricted = 0; restricted <= 1; ++restricted) {
        opts.reml = restricted;
        crpx_mixed_result *fit = NULL;
        check(crpx_mixed_fit(plan, &d, &opts, &fit));
        double rate = fit->variance * fit->scales[0] * fit->scales[0];
        printf("Gaussian\t%d\t%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\n",
               lambda, restricted ? "REML" : "ML", rate, fit->variance,
               fit->coefficients[0], fit->fitted[0], fit->log_likelihood);
        crpx_mixed_result_free(fit);
    }
    crpx_mixed_plan_free(plan);
}

static void binary(crpx_tree *tree, crpx_node_id *tips, int lambda)
{
    double x[] = {1,1,1,1}, y[] = {0,0,1,1}, beta = 0;
    crpx_regression_data d = {4, 1, x, y, NULL, NULL, NULL};
    crpx_trait_covariance_options trait;
    crpx_trait_covariance_options_init(&trait);
    trait.lambda = lambda;
    crpx_mixed_plan *plan = NULL;
    check(crpx_phylogenetic_mixed_plan_new(tree, tips, 4, &trait, NULL, 0, NULL, &plan));
    crpx_mixed_options opts;
    crpx_mixed_options_init(&opts, CRPX_GLM_BINOMIAL);
    double rates[] = {0, 0.25, 1, 2, 4, 8, 16};
    for (size_t i = 0; i < sizeof rates / sizeof *rates; ++i) {
        double sd = sqrt(rates[i]);
        crpx_mixed_result *r = NULL;
        check(crpx_mixed_evaluate(plan, &d, &opts, &beta, &sd, &r));
        printf("Bernoulli\t%d\tLaplace\t%g\tNA\t0\t%.12g\t%.12g\n",
               lambda, rates[i], r->fitted[0], r->log_likelihood);
        crpx_mixed_result_free(r);
    }
    crpx_mixed_plan_free(plan);
    if (lambda != 0) return;

    /* At lambda zero each of the four independent tips has variance 2*rate. */
    size_t group[] = {0,1,2,3}, nodes[] = {1,7,15,31};
    crpx_random_term term = {4, group, NULL, NULL};
    check(crpx_mixed_plan_new(4, NULL, &term, 1, &plan));
    double sd = sqrt(8.0);
    for (size_t i = 0; i < sizeof nodes / sizeof *nodes; ++i) {
        opts.quadrature = nodes[i];
        crpx_mixed_result *r = NULL;
        check(crpx_mixed_evaluate(plan, &d, &opts, &beta, &sd, &r));
        printf("Bernoulli\t0\tGH%zu\t4\tNA\t0\t%.12g\t%.12g\n",
               nodes[i], r->fitted[0], r->log_likelihood);
        crpx_mixed_result_free(r);
    }
    crpx_mixed_plan_free(plan);
}

int main(void)
{
    crpx_tree *tree = NULL;
    check(crpx_tree_from_newick("[&R]((A:1,B:1)U:1,(C:1,D:1)V:1)R;", &tree, NULL));
    const char *names[] = {"A","B","C","D"};
    crpx_node_id tips[4], pairs[8];
    for (size_t j = 0; j < 4; ++j)
        pairs[2*j] = pairs[2*j+1] = tips[j] = leaf(tree, names[j]);
    puts("response\tlambda\tmethod\trate\tresidual_variance\tintercept\tfitted_A\tlog_criterion");
    for (int l = 0; l <= 1; ++l) gaussian(tree, pairs, l);
    for (int l = 0; l <= 1; ++l) binary(tree, tips, l);
    crpx_tree_free(tree);
    return 0;
}
