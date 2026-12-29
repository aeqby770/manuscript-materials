\name{ComputeEventResponseProgramme}
\alias{ComputeEventResponseProgramme}
\alias{ProjectEventResponseProgramme}
\title{Fit and project an event response programme}
\description{Fit an expression response to event activity on a training set, then project cells using the fitted genes and response representation.}
\usage{
ComputeEventResponseProgramme(expr, event_activity, context,
  training_cells = seq_len(ncol(expr)), event_state = NULL,
  representation = c("linear", "event_prototypes", "state_continuous"))

ProjectEventResponseProgramme(model, expr, event_state = NULL)
}
\arguments{
  \item{expr}{Gene-by-cell expression matrix with gene identifiers on rows.}
  \item{event_activity}{Event activity associated with the expression profiles.}
  \item{context}{Observation context for each relevant cell or profile.}
  \item{training_cells}{Indices of cells used to fit the response.}
  \item{event_state}{Optional state labels for the events.}
  \item{representation}{Form of the response model to fit.}
  \item{model}{Response model returned by ComputeEventResponseProgramme.}
}
\value{The fit contains the training response and projection parameters. Projection returns a response vector named by cell.}
