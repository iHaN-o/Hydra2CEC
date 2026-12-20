#include "internal.h"
#include "inline.h"

void kissat_set_prs_export_clause_function(kissat *solver,
    prs_export_clause_callback callback, void *state) {
    assert(callback != NULL);
    solver->prsExportClause = callback;
    solver->prsExportState = state;
    assert(solver->exportedClause != NULL);
}

void kissat_set_prs_export_clause_filter_function(kissat *solver,
    prs_export_clause_filter_callback callback, void *state) {
    assert(callback != NULL);
    solver->prsExportClauseFilter = callback;
    solver->prsExportFilterState = state;
}

void kissat_set_prs_import_clause_function(kissat *solver, 
    prs_import_clause_callback callback, void *state) {
    assert(callback != NULL);
    solver->prsImportClause = callback;
    solver->prsImportState = state;
    assert(solver->importedClause != NULL);
}
